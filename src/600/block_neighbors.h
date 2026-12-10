/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_NEIGHBORS_H
#define CODEC2_BLOCK_NEIGHBORS_H

#include "block_neighbor_tables.h"
#include "block_gain_search.h"
#include "block_shape_search.h"
#include "block_pitch_search.h"
#include "block_timing.h"
#ifdef BLOCK_CONTEXT_ENABLED
#include "block_context_tables.h"
#endif

static int coarse_context(enum Allocation mode)
{
    return mode == COARSE_CONTEXT || mode == COARSE_CONTEXT_RANKED;
}

static int short_index_allowed(const struct frame *frame, enum Allocation mode)
{
    return coarse_context(mode) || frame->voiced == frame[-1].voiced;
}

static const uint16_t *coarse_neighbors(const struct frame *frame, enum Allocation mode)
{
    const struct frame *previous = frame - 1;
#ifdef BLOCK_VOICED_SPECTRAL_REFIT
    if (mode == COARSE_GAIN_PROJECTED_VOICED_REFIT && previous->voiced)
        return voiced_refit_neighbors[previous->first];
#endif
#ifdef BLOCK_CONTEXT_ENABLED
    if (coarse_context(mode)) {
        static const uint16_t (*const tables[2][2])[NEIGHBOR_COUNT] = {
            {context_00, context_01}, {context_10, context_11}
        };
        return tables[previous->voiced][frame->voiced][previous->first];
    }
#else
    (void)mode;
#endif
    return previous->voiced ? voiced_neighbors[previous->first] : unvoiced_neighbors[previous->first];
}

static int rank_width(enum Allocation mode, int rank)
{
    return mode == COARSE_CONTEXT_RANKED && rank < 4 ? 2 : NEIGHBOR_BITS;
}

static int neighbor_signal_present(const struct frame frames[FRAMES], int compressed,
                                   enum Allocation mode, unsigned position)
{
    return compressed && (int)position + base_shape_width(frames, mode) < BLOCK_BITS;
}

#ifdef BLOCK_SHAPE_PREFIX
#include "block_shape_prefix.h"
#endif

static int choose_nearby_shapes(struct frame frames[FRAMES], enum Allocation mode, float weights[],
                                struct MBEST *coarse, struct MBEST *refine, int rank[FRAMES])
{
    struct frame absolute[FRAMES];
    memcpy(absolute, frames, sizeof absolute);
    int saved = 0;
    for (int i = 1; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (!short_index_allowed(frame, mode))
            continue;
        const uint16_t *choices = coarse_neighbors(frame, mode);
        const int full_width = shape_books(frame, mode)[0].log2m;
        const int benefit = full_width - NEIGHBOR_BITS - 1;
        if (mode == COARSE_NEAR || mode == COARSE_GUIDED) {
            struct frame proposal = *frame;
            choose_two_stages(&proposal, mode, weights, coarse, refine, choices, NEIGHBOR_COUNT);
            if (proposal.base_error <= frame->base_error * (1.0f + 0.025f * benefit))
                *frame = proposal;
        }
        for (int j = 0; j < NEIGHBOR_COUNT; j++) {
            if (choices[j] == frame->first) {
                rank[i] = j;
                break;
            }
        }
        saved--;
        if (rank[i] >= 0)
            saved += full_width - rank_width(mode, rank[i]) - (mode == COARSE_CONTEXT_RANKED);
    }
    if (saved > 0)
        return 1;
    memcpy(frames, absolute, sizeof absolute);
    return 0;
}

static void guided_refinement_rates(const struct frame frames[FRAMES], int bits, int profile,
                                     int shape_width[FRAMES], int gain_width[FRAMES])
{
    if (profile < 3) {
        const enum Allocation policies[] = {ENTROPY_SPLIT, ENTROPY_SHAPE, ENTROPY_GAIN};
        prefix_refinement_rates(frames, policies[profile], bits, shape_width, gain_width);
        return;
    }
    const int shape_limit = FRAMES * MAX_REFINEMENT;
    int gain_bits = (bits + 1) / 3;
    if (bits - gain_bits > shape_limit)
        gain_bits = bits - shape_limit;
    allocate_refinements(frames, EVEN_SHAPE, bits - gain_bits, -1, shape_width);
    allocate_refinements(frames, EVEN_SHAPE, gain_bits, -1, gain_width);
}

static int decoded_motion(const struct frame *frame, enum Allocation mode)
{
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM], fine_expanded[SHAPE_DIM];
    const float *first = coarse_codeword(books, frame->first, expanded);
    const float *second = fine_codeword(books + 1, frame, mode, fine_expanded);
    int motion = 0;
    for (int k = 8; k < 23; k++) {
        const int middle = (int)lroundf(first[k] * 10.0f) + (int)lroundf(second[k] * 10.0f);
        const int end = (int)lroundf(first[GRID + k] * 10.0f) + (int)lroundf(second[GRID + k] * 10.0f);
        motion += abs(5 * middle / 4 - end);
    }
    return motion / 15;
}

static int refinement_motion(const struct frame frames[FRAMES], int index);

static void choose_spectral_motion(struct frame frames[FRAMES], enum Allocation mode)
{
    if (!spectral_motion_refinement(mode))
        return;
    int prior_end[15] = {0};
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        float shape[SHAPE_DIM];
        reconstructed_shape(frame, mode, 0, shape);
        int inside = 0, across = 0;
        for (int b = 0; b < 15; b++) {
            const int k = b + 8;
            const int middle = (int)lroundf(12.5f * shape[k]);
            const int end = (int)lroundf(10.0f * shape[GRID + k]);
            inside += abs(end - middle);
            across += abs(middle - prior_end[b]);
            prior_end[b] = end;
        }
        frame->refinement_group = 1 + (inside >= 15 * 52 || (i && across >= 15 * 70));
    }
}

static void coarse_refinement_rates(const struct frame frames[FRAMES], enum Allocation mode, int bits,
                                     int profile, int shape_width[FRAMES], int gain_width[FRAMES])
{
    if (joint_vector_mode(mode)) {
#ifdef BLOCK_QUIET_SHAPES
        int active_count = 0;
        for (int i = 0; i < FRAMES; i++)
            active_count += !frames[i].skip_shape;
        if (active_count < FRAMES) {
            int priority[FRAMES];
            for (int i = 0; i < FRAMES; i++)
                priority[i] = frames[i].skip_shape ? 0 : 100 + 45 * refinement_motion(frames, i) +
                                                           20 * !frames[i].voiced;
            const int limit = active_count * MAX_REFINEMENT;
            const int joint_bits = bits < limit ? bits : limit;
            const int extra = bits - joint_bits < limit ? bits - joint_bits : limit;
            distribute_refinements(priority, joint_bits, shape_width);
            distribute_refinements(priority, extra, gain_width);
            return;
        }
#endif
        const int joint_bits = bits < FRAMES * MAX_REFINEMENT ? bits : FRAMES * MAX_REFINEMENT;
        allocate_refinements(frames, ENTROPY_SPLIT, bits - joint_bits, -1, gain_width);
        if (mode == COARSE_GAIN_JOINT_VECTOR) {
            allocate_refinements(frames, ENTROPY_SPLIT, joint_bits, -1, shape_width);
        } else {
            int priority[FRAMES];
            for (int i = 0; i < FRAMES; i++) {
                const struct frame *frame = frames + i;
                const int *gain = block_gain_db10[frame->voiced][frame->gain];
                const int active = gain[0] > 90 || gain[1] > 90;
                const int motion = mode == COARSE_GAIN_SPECTRAL_PRIORITY ? frame->refinement_group == 2
                                                                         : refinement_motion(frames, i);
                priority[i] = 100 + active * (45 + 70 * motion + 20 * !frame->voiced);
                if (active && frame->voiced && voiced_refinement_priority(mode)) {
                    const int spectral_change = decoded_motion(frame, mode);
                    priority[i] += 90 + (spectral_change < 90 ? spectral_change : 90);
                }
            }
            distribute_refinements(priority, joint_bits, shape_width);
        }
        return;
    }
    guided_refinement_rates(frames, bits, profile, shape_width, gain_width);
    if (mode != COARSE_DETAIL_UNVOICED && mode != COARSE_DETAIL_MOTION)
        return;
    int shape_bits = 0;
    int priorities[FRAMES];
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const int *gain = block_gain_db10[frame->voiced][frame->gain];
        const int active = gain[0] > 80 || gain[1] > 80;
        const int voicing_change = i && frame[-1].voiced != frame->voiced;
        shape_bits += shape_width[i];
        priorities[i] = 100 + abs(gain[1] - gain[0]) / 4 + 40 * voicing_change;
        if (active) {
            priorities[i] += 75 * !frame->voiced;
            if (mode == COARSE_DETAIL_MOTION) {
                const int motion = decoded_motion(frame, mode);
                priorities[i] += motion < 120 ? motion : 120;
            }
        }
    }
    distribute_refinements(priorities, shape_bits, shape_width);
}

static float refinement_error(const struct frame *frame, enum Allocation mode, float weights[],
                              int shape_width, int gain_width)
{
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM];
    const float *coarse = coarse_codeword(books, frame->first, expanded);
    const float *fine = books[1].cb + SHAPE_DIM * frame->second;
    float spectral_error = frame->base_error;
    if (shape_width) {
        const int index = select_refinement(frame, HYBRID_SHAPE, shape_width, weights);
        const float *extra = shape_refinement_book(frame, shape_width) + SHAPE_DIM * index;
        spectral_error = 0.0f;
        for (int k = 0; k < SHAPE_DIM; k++) {
            const float delta = weights[k] * (frame->shape[k] - (coarse[k] + fine[k] + extra[k]));
            spectral_error += delta * delta;
        }
    }
    const float *gain = gain_trajectory32[frame->voiced][frame->gain];
    float middle_delta = frame->level[0] - gain[0], end_delta = frame->level[1] - gain[1];
    if (gain_width) {
        const int index = select_refinement(frame, HYBRID_GAIN, gain_width, weights);
        const float *extra = block_gain_refinements[frame->voiced][gain_width] + 2 * index;
        middle_delta -= extra[0];
        end_delta -= extra[1];
    }
    const float gain_error = middle_delta * middle_delta + 1.5625f * end_delta * end_delta;
    const float loudness = fminf(1.0f, fmaxf(0.2f, 0.03f * (frame->level[1] + 5.0f)));
    return loudness * (spectral_error / SHAPE_DIM + 0.45f * gain_error);
}

static int select_refinement_profile(const struct frame frames[FRAMES], enum Allocation mode, int bits,
                                     float weights[SHAPE_DIM])
{
    int profile = 0;
    float best = INFINITY;
    for (int option = 0; option < 4; option++) {
        int shape[FRAMES], gain[FRAMES];
        guided_refinement_rates(frames, bits, option, shape, gain);
        float score = 0.0f;
        for (int i = 0; i < FRAMES; i++)
            score += refinement_error(frames + i, mode, weights, shape[i], gain[i]);
        if (score < best) {
            profile = option;
            best = score;
        }
    }
    return profile;
}

static float joint_tail_search(struct frame *frame, enum Allocation mode, int shape_width, int gain_width,
                               const float weights[SHAPE_DIM])
{
    const float *gain = gain_trajectory32[frame->voiced][frame->gain];
    const float *gain_extra = gain_width ? block_gain_refinements[frame->voiced][gain_width] : NULL;
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM];
    const float *base = coarse_codeword(books, frame->first, expanded);
    const float *fine = books[1].cb + SHAPE_DIM * frame->second;
    const float *refinement = shape_width ? shape_refinement_book(frame, shape_width) : NULL;
    float best = INFINITY;
    for (int s = 0; s < 1 << shape_width; s++) {
        float offset[2] = {0}, sum[2] = {0}, energy[2] = {0};
        for (int k = 0; k < SHAPE_DIM; k++) {
            const int anchor = k / GRID;
            const float decoded = base[k] + fine[k] + (refinement ? refinement[s * SHAPE_DIM + k] : 0.0f);
            const float delta = (decoded - frame->shape[k]) * (anchor ? 1.0f : 1.25f);
            const float weight = weights[k] * weights[k];
            offset[anchor] += weight * delta;
            energy[anchor] += weight * delta * delta;
            sum[anchor] += weight;
        }
        for (int g = 0; g < 1 << gain_width; g++) {
            float delta[2], error = 0.0f;
            for (int anchor = 0; anchor < 2; anchor++) {
                delta[anchor] = gain[anchor] - frame->level[anchor] +
                                (gain_extra ? gain_extra[2 * g + anchor] : 0.0f);
                const float level_error = delta[anchor] * delta[anchor];
                const float absolute = energy[anchor] + 2.0f * offset[anchor] * delta[anchor] +
                                       sum[anchor] * level_error;
                error += absolute / sum[anchor] + (anchor ? 0.8f : 0.5f) * level_error;
            }
            const float predicted = 0.5f * (frame->level[0] + frame->level[1] + delta[0] + delta[1]);
            const float gap = predicted - frame->quarter_level[1];
            error += 0.5f * gain_gap_weight(frame, 1, frame->level[0], frame->level[1]) * gap * gap;
            if (error < best) {
                best = error;
                frame->refinement = s;
                frame->gain_extra = g;
            }
        }
    }
    const float activity = limit_spectrum(0.03f * (frame->level[1] + 5.0f), 0.2f, 1.0f);
    return activity * best;
}

static int select_joint_tail_profile(struct frame frames[FRAMES], enum Allocation mode, int bits,
                                     const float weights[SHAPE_DIM])
{
    int profile = 0;
    float best = INFINITY;
    for (int option = 0; option < 4; option++) {
        int shape[FRAMES], gain[FRAMES];
        guided_refinement_rates(frames, bits, option, shape, gain);
        float error = 0.0f;
        for (int i = 0; i < FRAMES; i++)
            error += joint_tail_search(frames + i, mode, shape[i], gain[i], weights);
        if (error < best) {
            best = error;
            profile = option;
        }
    }
    return profile;
}

static int refinement_limit(int available)
{
    const int limit = 2 * FRAMES * MAX_REFINEMENT;
    return available < limit ? available : limit;
}

static int refinement_motion(const struct frame frames[FRAMES], int index)
{
    const struct frame *frame = frames + index;
    const int *gain = block_gain_db10[frame->voiced][frame->gain];
    if (abs(gain[1] - gain[0]) >= 90)
        return 1;
    if (!index)
        return 0;
    const struct frame *previous = frame - 1;
    const int end = block_gain_db10[previous->voiced][previous->gain][1];
    return previous->voiced != frame->voiced || abs(gain[0] - end) >= 110;
}

static int fine_condition(const struct frame frames[FRAMES], int index)
{
    const struct frame *frame = frames + index;
    if (frame->voiced)
        return frame->pitch >= 15;
    return refinement_motion(frames, index);
}

static void choose_fine_groups(struct frame frames[FRAMES], enum Allocation mode, int compressed)
{
    if (!compressed || !conditioned_fine_mode(mode))
        return;
    for (int i = 0; i < FRAMES; i++)
        if (frames[i].voiced || mode == COARSE_FINE_CONTEXT)
            frames[i].fine_group = 1 + fine_condition(frames, i);
}

static void choose_refinement_group(struct frame frames[FRAMES], enum Allocation mode)
{
    if (mode == COARSE_REFIT || mode == COARSE_REFIT_MOTION || motion_refinement(mode)) {
        const int offset = mode == COARSE_REFIT_MOTION ? 2 : 1;
        for (int i = 0; i < FRAMES; i++)
            frames[i].refinement_group = mode == COARSE_REFIT ? 1 : offset + refinement_motion(frames, i);
    }
}

static void joint_residual(const struct frame *frame, enum Allocation mode, float residual[SHAPE_DIM + 2])
{
    const float *gain = gain_trajectory32[frame->voiced][frame->gain];
    residual[0] = frame->level[0] - gain[0];
    residual[1] = frame->level[1] - gain[1];
    float base[SHAPE_DIM];
    reconstructed_shape(frame, mode, 0, base);
    for (int k = 0; k < SHAPE_DIM; k++)
        residual[k + 2] = frame->shape[k] - base[k];
}

static void subframe_residuals(const struct frame *frame, int packet_index, enum Allocation mode,
                                float residual[2 * SUBFRAME_BANDS])
{
    for (int gap = 0; gap < 2; gap++) {
        if (!gap && (!packet_index || mode == COARSE_GAIN_SUBFRAME_LATE)) {
            memset(residual, 0, SUBFRAME_BANDS * sizeof *residual);
            continue;
        }
        const float *left = gap ? frame->shape : frame[-1].shape + GRID;
        const float *right = frame->shape + gap * GRID;
        const float left_level = gap ? frame->level[0] : frame[-1].level[1];
        const float right_level = frame->level[gap];
        const float level = frame->quarter_level[gap] - 0.5f * (left_level + right_level);
        for (int band = 0; band < SUBFRAME_BANDS; band++) {
            const int first = 5 * band;
            const int end = first + 5 < GRID ? first + 5 : GRID;
            float error = 0.0f;
            for (int k = first; k < end; k++) {
                const float expected = gap ? 0.5f * (1.25f * left[k] + right[k])
                                           : 0.5f * (left[k] + 1.25f * right[k]);
                error += frame->quarter[gap][k] - expected;
            }
            residual[gap * SUBFRAME_BANDS + band] = limit_spectrum(level + error / (end - first), -9.0f, 9.0f);
        }
    }
}

#ifdef BLOCK_JOINT_VECTORS
static void trace_subframe_predictor(rsvc_spectral_core *c2, const struct frame frames[FRAMES], enum Allocation mode,
                                     const int shape_width[FRAMES], const int gain_width[FRAMES], FILE *trace)
{
    float previous[GRID];
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        float anchors[2][GRID], levels[2];
        decode_anchors(c2, frame, shape_width[i], gain_width[i], mode, c2->post_filter_en, anchors, levels);
        const int bank = 2 * frame->voiced + frame->refinement_group - 1;
        float row[4 + 2 * SUBFRAME_BANDS] = {bank, shape_width[i], frame->refinement, i > 0};
        for (int gap = i == 0; gap < 2; gap++) {
            const float *left = gap ? anchors[0] : previous;
            float target[GRID];
            memcpy(target, frame->quarter[gap], sizeof target);
            if (c2->post_filter_en)
                rsvc_spectral_post_filter_newamp1(target, c2->rate_K_sample_freqs_kHz, GRID, 1.5f);
            for (int band = 0; band < SUBFRAME_BANDS; band++) {
                const int start = 5 * band, stop = start + 5 < GRID ? start + 5 : GRID;
                float total = 0.0f;
                for (int k = start; k < stop; k++)
                    total += target[k] + frame->quarter_level[gap] - 0.5f * (left[k] + anchors[gap][k]);
                row[4 + gap * SUBFRAME_BANDS + band] = limit_spectrum(total / (stop - start), -8.0f, 8.0f);
            }
        }
        memcpy(previous, anchors[1], sizeof previous);
        if (fwrite(row, sizeof *row, sizeof row / sizeof *row, trace) != sizeof row / sizeof *row)
            return;
    }
}

static void select_joint_vector(struct frame *frame, int packet_index, enum Allocation mode, int shape_width, int gain_width,
                                float weights[SHAPE_DIM])
{
    if (!shape_width) {
        frame->gain_extra = select_refinement(frame, HYBRID_GAIN, gain_width, weights);
        return;
    }
    float target[SUBFRAME_DIM];
    joint_residual(frame, mode, target);
    const float *book = joint_vector_book(frame, mode, shape_width);
    const int dimensions = joint_vector_dimensions(mode);
    float weighted[SUBFRAME_DIM] = {4.2f, 5.0f};
    memcpy(weighted + 2, weights, SHAPE_DIM * sizeof *weights);
    if (subframe_refinement(mode)) {
        subframe_residuals(frame, packet_index, mode, target + SHAPE_DIM + 2);
        const float emphasis = mode == COARSE_GAIN_SUBFRAME_WIDE ? 1.45f : 0.78f;
        for (int i = SHAPE_DIM + 2; i < dimensions; i++)
            weighted[i] = i < SHAPE_DIM + 2 + SUBFRAME_BANDS && !packet_index ? 0.0f : emphasis;
    }
    frame->refinement = nearest(book, 1 << shape_width, target, weighted, dimensions);
    if (gain_width) {
        const float *chosen = book + dimensions * frame->refinement;
        if (has_secondary_spectrum(frame)) {
            float residual[SHAPE_DIM];
            for (int k = 0; k < SHAPE_DIM; k++)
                residual[k] = (target[k + 2] - chosen[k + 2]) / 0.72f;
            frame->gain_extra = nearest(shape_refinement_book(frame, gain_width), 1 << gain_width,
                                         residual, weights, SHAPE_DIM);
        } else {
            const float *extra = block_gain_refinements[frame->voiced][gain_width];
            const float level[2] = {target[0] - chosen[0], target[1] - chosen[1]};
            frame->gain_extra = nearest(extra, 1 << gain_width, level, weighted, 2);
        }
    }
}
#endif

static int quarter_target(const struct frame frames[FRAMES], enum Allocation mode, int available)
{
    if (!quarter_mode(mode) || available < quarter_bits(mode) + 4)
        return -1;
    int best = -1, best_priority = INT_MIN;
    const int first = mode == COARSE_QUARTER_RETIME ? 2 : 1;
    for (int position = first; position < 2 * FRAMES; position++) {
        const int frame_index = position / 2;
        const int gap = position % 2;
        const struct frame *frame = frames + frame_index;
        const struct frame *previous = gap ? frame : frame - 1;
        const int left = block_gain_db10[previous->voiced][previous->gain][gap ? 0 : 1];
        const int right = block_gain_db10[frame->voiced][frame->gain][gap];
        const int peak = left > right ? left : right;
        const int motion = abs(right - left);
        const int transition = previous->voiced != frame->voiced;
        if (peak <= -80 || (!transition && frame->voiced && motion < 140))
            continue;
        const int priority = 2 * motion + peak / 4 + 110 * transition + 30 * !frame->voiced;
        if (priority > best_priority) {
            best_priority = priority;
            best = position;
        }
    }
    return best;
}

static int unvoiced_cue_target(const struct frame frames[FRAMES], enum Allocation mode, int available)
{
    if (!voicing_cue_mode(mode) || available < 3)
        return -1;
    int best = -1, priority = INT_MIN;
    for (int i = 1; i < FRAMES; i++) {
        const struct frame *frame = frames + i, *previous = frame - 1;
        const int *gain = block_gain_db10[frame->voiced][frame->gain];
        const int left = block_gain_db10[previous->voiced][previous->gain][1];
        const int middle = gain[0], right = gain[1];
        int hop, score;
        if (mode == COARSE_VOICING_GAP) {
            const int flank = left < right ? left : right;
            if (!frame->voiced || !previous->voiced || flank < 150 || flank - middle < 40)
                continue;
            hop = 2;
            score = flank - middle;
        } else {
            const int peak = left > right ? left : right;
            if (frame->voiced == previous->voiced || peak < 120)
                continue;
            hop = previous->voiced ? 1 : 2;
            score = peak / 4 + abs(middle - left) + abs(right - middle);
        }
        if (score > priority) {
            priority = score;
            best = i * HOPS + hop;
        }
    }
    return best;
}

#ifdef BLOCK_MIXED_EXCITATION
static int excitation_target(const struct frame frames[FRAMES], enum Allocation mode, int available)
{
    if (!excitation_hint_mode(mode) || available < 7)
        return -1;
    int best = -1, best_score = INT_MIN;
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const struct frame *previous = i ? frame - 1 : frame;
        if (!frame->voiced && !previous->voiced)
            continue;
        const int *gain = block_gain_db10[frame->voiced][frame->gain];
        const int peak = gain[0] > gain[1] ? gain[0] : gain[1];
        if (peak < 120)
            continue;
        const int crossing = i ? abs(block_gain_db10[previous->voiced][previous->gain][1] - gain[0]) : 0;
        const int score = abs(gain[1] - gain[0]) + crossing / 2 + peak / 4 +
                          65 * (frame->voiced != previous->voiced);
        if (score > best_score) {
            best = i;
            best_score = score;
        }
    }
    return best;
}

static float measured_noise(const struct frame *frame, int start, int end)
{
    float total = 0.0f, weights = 0.0f;
    for (int i = start; i < end; i++) {
        if (!(frame->observed_voicing & (1u << i)))
            continue;
        const float level = (i & 1) ? frame->level[i / 2] : frame->quarter_level[i / 2];
        const float weight = fminf(1.0f, fmaxf(0.2f, (level + 12.0f) / 45.0f));
        total += weight * frame->highband_period[i];
        weights += weight;
    }
    if (!weights)
        return 0.0f;
    return fminf(0.84f, fmaxf(0.0f, (0.76f - total / weights) * 1.4f));
}

static int select_excitation(const struct frame *frame, enum Allocation mode)
{
    if (mode == COARSE_EXCITATION_LEVEL)
        return (int)(measured_noise(frame, 0, HOPS) / 0.28f + 0.5f);
    const int early = measured_noise(frame, 0, 2) >= 0.36f;
    const int late = measured_noise(frame, 2, HOPS) >= 0.36f;
    return 2 * early + late;
}
#endif

static int select_quarter_hint(rsvc_spectral_core *c2, const struct frame frames[FRAMES],
                               const int shape_width[FRAMES], const int gain_width[FRAMES],
                               enum Allocation mode, int target, FILE *trace)
{
    const int index = target / 2;
    const int gap = target % 2;
    float anchors[2][GRID], preceding[2][GRID], levels[2];
    const int use_filter = quarter_book_mode(mode) && c2->post_filter_en;
    decode_anchors(c2, frames + index, shape_width[index], gain_width[index], mode, use_filter, anchors, levels);
    if (!gap)
        decode_anchors(c2, frames + index - 1, shape_width[index - 1], gain_width[index - 1],
                       mode, use_filter, preceding, levels);
    const float *left = gap ? anchors[0] : preceding[1];
    const float *right = anchors[gap];
    const float *observed = frames[index].quarter[gap];
    if (quarter_book_mode(mode)) {
        const int voiced = frames[index].voiced;
        float row[1 + GRID] = {voiced};
        for (int k = 0; k < GRID; k++) {
            const float target_db = observed[k] + frames[index].quarter_level[gap];
            const float difference = target_db - 0.5f * (left[k] + right[k]);
            row[1 + k] = fmaxf(-10.0f, fminf(10.0f, difference));
        }
        if (trace) {
            fwrite(row, sizeof *row, sizeof row / sizeof *row, trace);
            return 0;
        }
#ifdef BLOCK_TRAINED_QUARTERS
        float weights[GRID];
        for (int k = 0; k < GRID; k++) {
            const float frequency = c2->rate_K_sample_freqs_kHz[k];
            weights[k] = frequency >= 1.0f && frequency <= 3.6f ? 1.25f : 1.0f;
        }
        const int bits = quarter_bits(mode);
        return nearest(quarter_correction_tables[bits - 2][voiced], 1 << bits, row + 1, weights, GRID);
#else
        return 0;
#endif
    }
    float best_error = INFINITY;
    int best = 0;
    for (int code = 0; code < 4; code++) {
        float error = 0.0f;
        for (int k = 0; k < GRID; k++) {
            const float frequency = c2->rate_K_sample_freqs_kHz[k];
            const float decoded = quarter_spectrum(left[k], right[k], frequency, mode, code);
            const float weight = frequency >= 1.0f && frequency <= 3.6f ? 1.5f : 1.0f;
            const float difference = decoded - (observed[k] + frames[index].quarter_level[gap]);
            error += weight * difference * difference;
        }
        if (error < best_error) {
            best_error = error;
            best = code;
        }
    }
    return best;
}

static float retimed_shape_error(const struct frame *frame, const float shape[SHAPE_DIM],
                                 const float previous[SHAPE_DIM], const float next[SHAPE_DIM],
                                 const float weights[SHAPE_DIM], int code)
{
    float total = code ? 5.0f : 0.0f;
    for (int hop = 1; hop < HOPS; hop++) {
        float amount[3];
        retimed_shape_weights(hop, code, amount);
        for (int k = 0; k < GRID; k++) {
            const float target = hop == 2 ? 1.25f * frame->shape[k] : frame->quarter[hop / 2][k];
            const float estimated = amount[0] * previous[GRID + k] + amount[1] * 1.25f * shape[k] +
                                    amount[2] * shape[GRID + k];
            total += weights[k] * weights[k] * squared_difference(estimated, target);
        }
    }
    for (int k = 0; k < GRID; k++) {
        const float end = shape[GRID + k];
        float error = squared_difference(end, frame->shape[GRID + k]);
        if (next) {
            const float estimate = 0.5f * (end + 1.25f * next[k]);
            error += 0.4f * squared_difference(estimate, frame[1].quarter[0][k]);
        }
        total += weights[k] * weights[k] * error;
    }
    return total;
}

static int select_retimed_shape(struct frame frames[FRAMES], int index, const int widths[FRAMES],
                                float weights[SHAPE_DIM])
{
    struct frame *frame = frames + index;
    const int width = widths[index];
    float previous[SHAPE_DIM], next[SHAPE_DIM], decoded[SHAPE_DIM];
    reconstructed_shape(frame - 1, COARSE_QUARTER_RETIME, widths[index - 1], previous);
    const float *following = NULL;
    if (index + 1 < FRAMES) {
        reconstructed_shape(frame + 1, COARSE_QUARTER_RETIME, widths[index + 1], next);
        following = next;
    }
    reconstructed_shape(frame, COARSE_QUARTER_RETIME, width, decoded);
    float best = retimed_shape_error(frame, decoded, previous, following, weights, 0);
    int choice = 0;
    for (int code = 1; code <= 2; code++) {
        struct frame candidate = *frame;
        for (int k = 0; k < GRID; k++)
            candidate.shape[k] = 0.8f * frame->quarter[code - 1][k];
        struct MBEST_LIST shortlist[SPECTRAL_CANDIDATES];
        shortlist_fine(&candidate, COARSE_QUARTER_RETIME, weights, shortlist);
        for (int i = 0; i < SPECTRAL_CANDIDATES; i++) {
            candidate.second = shortlist[i].index[0];
            for (int j = 0; j < 1 << width; j++) {
                candidate.refinement = j;
                reconstructed_shape(&candidate, COARSE_QUARTER_RETIME, width, decoded);
                const float score = retimed_shape_error(frame, decoded, previous, following, weights, code);
                if (score < best) {
                    best = score;
                    choice = code;
                    frame->second = candidate.second;
                    frame->refinement = j;
                }
            }
        }
    }
    return choice;
}

static void fit_trajectory_anchors(struct frame frames[FRAMES], enum Allocation mode)
{
    enum { anchors = 2 * FRAMES };
    const int fit_levels = fitted_gain_mode(mode);
    float gap_weight[anchors + 1] = {0};
    for (int j = 1; j < anchors; j++) {
        const int gap = j % 2;
        const struct frame *frame = frames + j / 2;
        const struct frame *previous = gap ? frame : frame - 1;
        const int left = gap ? 0 : 1;
        const int right = gap;
        if (mode == COARSE_TRAJECTORY_FIT) {
            gap_weight[j] = 0.75f;
        } else {
            gap_weight[j] = gain_gap_weight(frame, gap, previous->level[left], frame->level[right]);
        }
    }

    /* Normal equations for the original anchors and the intervening 10 ms samples. */
    float diagonal[anchors], upper[anchors], elimination[anchors] = {0};
    for (int j = 0; j < anchors; j++) {
        upper[j] = 0.25f * gap_weight[j + 1];
        diagonal[j] = 1.0f + upper[j] + 0.25f * gap_weight[j];
        if (j) {
            elimination[j] = upper[j - 1] / diagonal[j - 1];
            diagonal[j] -= elimination[j] * upper[j - 1];
        }
    }

    const int dimensions = fit_levels ? 1 : GRID;
    for (int k = 0; k < dimensions; k++) {
        float target[anchors], solved[anchors], observed[anchors];
        for (int j = 0; j < anchors; j++) {
            const struct frame *frame = frames + j / 2;
            const int end = j % 2;
            target[j] = fit_levels ? frame->level[end] : frame->shape[end * GRID + k] * (end ? 1.0f : 1.25f);
            observed[j] = fit_levels ? frame->quarter_level[end] : frame->quarter[end][k];
        }
        for (int j = 0; j < anchors; j++) {
            float right = target[j] + 0.5f * gap_weight[j] * observed[j];
            if (j + 1 < anchors)
                right += 0.5f * gap_weight[j + 1] * observed[j + 1];
            solved[j] = j ? right - elimination[j] * solved[j - 1] : right;
        }
        for (int j = anchors - 1; j >= 0; j--) {
            if (j + 1 < anchors)
                solved[j] -= upper[j] * solved[j + 1];
            solved[j] /= diagonal[j];
            const float delta = fmaxf(-4.0f, fminf(4.0f, solved[j] - target[j]));
            const int end = j % 2;
            if (fit_levels)
                frames[j / 2].level[end] = fmaxf(-12.0f, target[j] + delta);
            else
                frames[j / 2].shape[end * GRID + k] = (target[j] + delta) * (end ? 1.0f : 0.8f);
        }
    }
    if (fit_levels && !gain_search_mode(mode) && !conditioned_fine_mode(mode) && mode != COARSE_GAIN_REFINEMENT_JOINT)
        for (int i = 0; i < FRAMES; i++)
            frames[i].gain = quantize_gain(frames + i);
}

static void speech_band_weights(const rsvc_spectral_core *c2, const struct frame *frame, enum Allocation mode,
                                 const float baseline[SHAPE_DIM], float adjusted[SHAPE_DIM])
{
    for (int anchor = 0; anchor < 2; anchor++) {
        const int voiced = (frame->observed_voicing >> (2 * anchor + 1)) & 1;
        const float *shape = frame->shape + anchor * GRID;
        for (int k = 0; k < GRID; k++) {
            const float frequency = c2->rate_K_sample_freqs_kHz[k];
            const float consonant = limit_spectrum((frequency - 1.25f) / 1.6f, 0.0f, 1.0f);
            const float vowel = limit_spectrum(1.0f - fabsf(frequency - 1.45f) / 1.25f, 0.0f, 1.0f);
            const int index = anchor * GRID + k;
            float emphasis = voiced ? 0.85f + 0.32f * vowel : 0.78f + 0.60f * consonant;
            if (mode == COARSE_GAIN_SALIENCE_BANDS && k >= 2 && k < GRID - 2) {
                const float local_peak = shape[k] - 0.5f * (shape[k - 2] + shape[k + 2]);
                const float prominence = limit_spectrum(local_peak / 7.0f, 0.0f, 1.0f);
                emphasis *= 0.86f + 0.46f * prominence;
            }
            adjusted[index] = baseline[index] * emphasis;
        }
    }
}

static void compensate_band_energy(rsvc_spectral_core *c2, struct frame frames[FRAMES],
                                   float targets[FRAMES][2])
{
    float previous = 0.0f;
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        float decoded[2][GRID], levels[2], correction[2];
        decode_anchors(c2, frame, 0, 0, COARSE_GAIN_BAND_ENERGY, c2->post_filter_en, decoded, levels);
        for (int anchor = 0; anchor < 2; anchor++) {
            float observed[GRID];
            for (int k = 0; k < GRID; k++)
                observed[k] = frame->shape[anchor * GRID + k] * (anchor ? 1.0f : 1.25f);
            if (c2->post_filter_en)
                rsvc_spectral_post_filter_newamp1(observed, c2->rate_K_sample_freqs_kHz, GRID, 1.5f);
            float input_energy = 0.0f, output_energy = 0.0f;
            for (int k = 0; k < GRID; k++) {
                const float f = c2->rate_K_sample_freqs_kHz[k];
                const float weight = fmaxf(0.0f, fminf((f - 0.35f) / 0.7f, (3.75f - f) / 0.7f));
                input_energy += weight * POW10F(0.1f * observed[k]);
                output_energy += weight * POW10F(0.1f * (decoded[anchor][k] - levels[anchor]));
            }
            const float delta = 6.5f * log10f(input_energy / output_energy);
            correction[anchor] = limit_spectrum(delta, -3.0f, 3.0f);
            targets[i][anchor] += correction[anchor];
            frame->level[anchor] += correction[anchor];
        }
        frame->quarter_level[0] += 0.5f * (previous + correction[0]);
        frame->quarter_level[1] += 0.5f * (correction[0] + correction[1]);
        previous = correction[1];
    }
}

#if defined(BLOCK_SHAPE_PREFIX) && defined(BLOCK_JOINT_VECTORS)
static float joint_packet_distortion(const struct frame frames[FRAMES], enum Allocation mode,
                                     int bits, float weights[SHAPE_DIM])
{
    int shape_width[FRAMES], gain_width[FRAMES];
    coarse_refinement_rates(frames, mode, refinement_limit(bits), 0, shape_width, gain_width);
    float total = 0.0f;
    for (int i = 0; i < FRAMES; i++) {
        struct frame frame = frames[i];
        select_joint_vector(&frame, i, mode, shape_width[i], gain_width[i], weights);
        float residual[SHAPE_DIM + 2];
        joint_residual(&frame, mode, residual);
        if (shape_width[i]) {
            const float *delta = joint_vector_book(&frame, mode, shape_width[i]) + (SHAPE_DIM + 2) * frame.refinement;
            for (int k = 0; k < SHAPE_DIM + 2; k++)
                residual[k] -= delta[k];
        }
        if (gain_width[i]) {
            const float *delta = block_gain_refinements[frame.voiced][gain_width[i]] + 2 * frame.gain_extra;
            residual[0] -= delta[0];
            residual[1] -= delta[1];
        }
        float error = 17.64f * residual[0] * residual[0] + 25.0f * residual[1] * residual[1];
        for (int k = 0; k < SHAPE_DIM; k++) {
            const float difference = weights[k] * residual[k + 2];
            error += difference * difference;
        }
        const float activity = limit_spectrum((fmaxf(frame.level[0], frame.level[1]) + 8.0f) / 27.0f, 0.16f, 1.0f);
        total += activity * error / SHAPE_DIM;
    }
    return total;
}

static int cheaper_coarse_choices(const struct frame *frame, const struct frame *previous, enum Allocation mode,
                                 uint16_t candidates[NEIGHBOR_COUNT + 12])
{
    const uint16_t *neighbors = previous && previous->voiced == frame->voiced
        ? (frame->voiced ? voiced_neighbors[previous->first] : unvoiced_neighbors[previous->first]) : NULL;
    const uint16_t *global = coarse_global_indices[frame->voiced];
    const int limit = shape_symbol_width(choose_shape_symbols(frame, previous, mode).coarse);
    struct frame option = *frame;
    int count = 0;
    for (int i = 0; i < (neighbors ? NEIGHBOR_COUNT + 12 : 12); i++) {
        option.first = i < 12 ? global[i] : neighbors[i - 12];
        if (shape_symbol_width(choose_shape_symbols(&option, previous, mode).coarse) < limit)
            candidates[count++] = option.first;
    }
    return count;
}

static void choose_cheaper_fine(struct frame *proposal, const struct frame *previous,
                                enum Allocation mode, const float weights[SHAPE_DIM])
{
    const struct spectral_codebook *books = shape_books(proposal, mode);
    float expanded[SHAPE_DIM];
    const float *base = coarse_codeword(books, proposal->first, expanded);
    const int limit = shape_symbol_width(choose_shape_symbols(proposal, previous, mode).fine);
    struct frame option = *proposal;
    float best = INFINITY;
    const uint16_t *indices = fine_global_indices[proposal->voiced];
    const struct prefix_word *words = fine_global_words[fine_prefix_context(proposal)];
    for (int i = 0; i < COMMON_SHAPE; i++) {
        option.second = indices[i];
        if (words[i].width >= limit)
            continue;
        const float *fine = books[1].cb + option.second * SHAPE_DIM;
        float score = 0.0f;
        for (int k = 0; k < SHAPE_DIM; k++) {
            const float difference = weights[k] * (proposal->shape[k] - base[k] - fine[k]);
            score += difference * difference;
        }
        if (score < best) {
            best = score;
            proposal->second = option.second;
            proposal->base_error = score;
        }
    }
}

static void search_shape_prefix_rates(struct frame frames[FRAMES], enum Allocation mode, int available,
                                      float weights[SHAPE_DIM], struct MBEST *first, struct MBEST *second)
{
    struct shape_symbols entries[FRAMES];
    const int literal = base_shape_width(frames, mode);
    int coded = shape_prefix_cost(frames, mode, entries);
    int budget = available - (coded < literal ? coded : literal);
    const float savings_value = mode == COARSE_GAIN_SHAPE_PREFIX_RD_WIDE ? 0.65f :
                                mode == COARSE_GAIN_SHAPE_PREFIX_RD_QUIET ? 0.35f : 0.0f;
    float best = joint_packet_distortion(frames, mode, budget, weights) - savings_value * budget;
    const float tolerance = mode == COARSE_GAIN_SHAPE_PREFIX_RD_WIDE ? 0.40f :
                            mode == COARSE_GAIN_SHAPE_PREFIX_RD_FINE ? 0.12f : 0.22f;
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        const struct frame *previous = i ? frame - 1 : NULL;
        const struct frame original = *frame;
        const float activity = fmaxf(original.level[0], original.level[1]);
        if (mode == COARSE_GAIN_SHAPE_PREFIX_RD_QUIET && activity > (original.voiced ? 5.0f : 18.0f))
            continue;
        struct frame selected = original;
        int selected_budget = budget;
        const int first_type = mode == COARSE_GAIN_SHAPE_PREFIX_RD_FINE;
        for (int type = first_type; type < 2; type++) {
            struct frame proposal = original;
            if (!type) {
                uint16_t candidates[NEIGHBOR_COUNT + 12];
                const int count = cheaper_coarse_choices(frame, previous, mode, candidates);
                if (!count)
                    continue;
                choose_two_stages(&proposal, mode, weights, first, second, candidates, count);
            } else {
                choose_cheaper_fine(&proposal, previous, mode, weights);
            }
            if (proposal.first == original.first && proposal.second == original.second)
                continue;
            if (activity > 10.0f && proposal.base_error > original.base_error * (1.0f + tolerance))
                continue;
            *frame = proposal;
            coded = shape_prefix_cost(frames, mode, entries);
            const int proposed_budget = available - coded;
            if (coded < literal && proposed_budget > budget) {
                const float score = joint_packet_distortion(frames, mode, proposed_budget, weights) -
                                    savings_value * proposed_budget;
                if (score < best) {
                    best = score;
                    selected = proposal;
                    selected_budget = proposed_budget;
                }
            }
            *frame = original;
        }
        *frame = selected;
        budget = selected_budget;
    }
}
#endif

#ifdef BLOCK_PACKET_PREDICTION
#include "block_packet_prediction.h"
#include "joint_search.h"
#endif
#ifdef BLOCK_DECODED_RERANK
#include "block_decoded_lattice.h"
#include "block_voiced_index_search.h"
#endif

static void encode_coarse_block(rsvc_spectral_core *c2, unsigned char bits[BLOCK_BYTES], short pcm[BLOCK_SAMPLES],
                                enum Allocation mode, struct MBEST *first, struct MBEST *second, FILE *quarter_trace,
                                int projected_refinement_trace)
{
#ifndef BLOCK_PROJECTED_SHAPE
    (void)projected_refinement_trace;
#endif
    struct frame frames[FRAMES] = {0};
    float weights[SHAPE_DIM];
    shape_weights(c2, weights);
    for (int i = 0; i < FRAMES; i++)
        observe(c2, pcm + i * FRAME_SAMPLES, frames + i, mode);
    if (voicing_search_mode(mode)) {
        const float unvoiced_cost = mode == COARSE_VOICING_RELEASE ? 1.8f : 1.0f;
        c2->voicing_left = search_endpoint_voicing(frames, c2->voicing_left, unvoiced_cost);
    }
    float gain_targets[FRAMES][2];
    if (gain_search_mode(mode) || gain_refinement_search_mode(mode) || conditioned_fine_mode(mode))
        for (int i = 0; i < FRAMES; i++)
            memcpy(gain_targets[i], frames[i].level, sizeof gain_targets[i]);
#ifdef BLOCK_GAIN_MATRIX
    if (gain_matrix_mode(mode))
        search_matrix_gains(frames, mode);
    else
#endif
    if (gain_search_mode(mode) || mode == COARSE_GAIN_REFINEMENT_JOINT || conditioned_fine_mode(mode)) {
        const float bit_cost = mode == COARSE_GAIN_SEARCH_RATE ? 3.0f :
                               mode == COARSE_GAIN_SEARCH_COMPACT ? 9.0f : 0.0f;
        search_gain_indices(frames, gain_targets, bit_cost);
    }
    if ((trajectory_mode(mode) || fitted_gain_mode(mode)) && !gain_matrix_mode(mode))
        fit_trajectory_anchors(frames, mode);
#ifdef BLOCK_JOINT_PITCH_GAIN
    if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN)
        for (int i = 0; i < FRAMES; i++)
            if (frames[i].voiced)
                set_joint_pitch_gain(frames + i, joint_pitch_gain_index[frames[i].pitch][frames[i].gain]);
#endif
    if (pitch_search_mode(mode))
        search_pitch_indices(frames, mode == COARSE_PITCH_SEARCH_RATE ? 0.65f : 0.0f);
#ifdef BLOCK_PITCH_TRIPLETS
    if (mode == COARSE_GAIN_PITCH_TRIPLET_NEAR && use_prefix(frames, mode))
        retarget_pitch_triplet(frames, mode);
#endif
    int compressed = use_prefix(frames, mode);
    choose_shape_rates(frames, mode, compressed);
#ifdef BLOCK_QUIET_SHAPES
    choose_quiet_shapes(frames, mode, compressed);
#endif
    choose_fine_groups(frames, mode, compressed);
    choose_refinement_group(frames, mode);
    const int adaptive_bands = mode == COARSE_GAIN_VOICING_BANDS || mode == COARSE_GAIN_SALIENCE_BANDS;
    float adapted[SHAPE_DIM];
#ifdef BLOCK_PREDICTION_SEARCH_DEPTH
    int prediction_alternatives[FRAMES][PREDICTION_ALTERNATIVES];
#endif
    for (int i = 0; i < FRAMES; i++) {
        if (skips_spectrum(frames + i))
            continue;
        if (adaptive_bands)
            speech_band_weights(c2, frames + i, mode, weights, adapted);
        if (mode != COARSE_GAIN_PACKET_PREDICT_UNVOICED)
            first_two_stages(frames + i, mode, adaptive_bands ? adapted : weights, first, second);
#ifdef BLOCK_PREDICTION_SEARCH_DEPTH
        if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED)
            collect_prediction_alternatives(frames + i, first, prediction_alternatives[i]);
#endif
    }
    if (mode == COARSE_GAIN_BAND_ENERGY) {
        compensate_band_energy(c2, frames, gain_targets);
        search_gain_indices(frames, gain_targets, 0.0f);
        compressed = use_prefix(frames, mode);
        int old_rate[FRAMES];
        for (int i = 0; i < FRAMES; i++)
            old_rate[i] = frames[i].full_shape;
        choose_shape_rates(frames, mode, compressed);
        for (int i = 0; i < FRAMES; i++)
            if (frames[i].full_shape != old_rate[i])
                first_two_stages(frames + i, mode, weights, first, second);
    }

#ifdef BLOCK_PACKET_PREDICTION
    if (quarter_trace && mode == COARSE_GAIN_PACKET_PREDICT_TRACE) {
        trace_packet_spectrum_prediction(frames, mode, quarter_trace);
        return;
    }
#ifdef BLOCK_PREDICTION_SEARCH_DEPTH
    if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED)
        search_packet_spectrum_prediction(frames, mode, weights, prediction_alternatives);
    else
#endif
    if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
        choose_learned_joint(frames, mode, c2->rate_K_sample_freqs_kHz, weights, first);
        refine_with_following_shape(frames, mode, c2->rate_K_sample_freqs_kHz, weights);
    } else
        apply_packet_spectrum_prediction(frames, mode, weights);
    if (quarter_trace && mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
        trace_predictive_innovations(frames, mode, quarter_trace);
        return;
    }
#endif
    if (quarter_trace && mode == COARSE_GAIN_SHAPE_INDEX_TRACE) {
        uint16_t rows[FRAMES][5];
        for (int i = 0; i < FRAMES; i++) {
            const struct frame *frame = frames + i;
            rows[i][0] = frame->voiced;
            rows[i][1] = compressed;
            rows[i][2] = frame->gain;
            rows[i][3] = frame->first;
            rows[i][4] = frame->second;
        }
        fwrite(rows, sizeof rows[0], FRAMES, quarter_trace);
        return;
    }
    memset(bits, 0, BLOCK_BYTES);
    unsigned position = 0;
    write_prefix_parameters(bits, &position, frames, compressed, mode);
    int use_nearby = 0, rank[FRAMES];
#ifdef BLOCK_SHAPE_PREFIX
    int use_shape_prefix = 0;
    struct shape_symbols shape_entries[FRAMES];
#endif
    for (int i = 0; i < FRAMES; i++)
        rank[i] = -1;
    if (neighbor_signal_present(frames, compressed, mode, position)) {
#ifdef BLOCK_SHAPE_PREFIX
        if (shape_prefix_mode(mode)) {
#ifdef BLOCK_JOINT_VECTORS
            if (mode == COARSE_GAIN_SHAPE_PREFIX_RD || mode == COARSE_GAIN_SHAPE_PREFIX_RD_WIDE ||
                mode == COARSE_GAIN_SHAPE_PREFIX_RD_QUIET || mode == COARSE_GAIN_SHAPE_PREFIX_RD_FINE)
                search_shape_prefix_rates(frames, mode, BLOCK_BITS - (int)position - 1, weights, first, second);
#endif
            const int literal = base_shape_width(frames, mode);
            const int prefix_cost = shape_prefix_cost(frames, mode, shape_entries);
            if (mode == COARSE_GAIN_SHAPE_PREFIX_CHOICE) {
                int neighbor_cost = literal;
                if (choose_nearby_shapes(frames, mode, weights, first, second, rank)) {
                    for (int i = 1; i < FRAMES; i++) {
                        if (!short_index_allowed(frames + i, mode))
                            continue;
                        const int width = shape_books(frames + i, mode)[0].log2m;
                        neighbor_cost += 1 - (rank[i] >= 0 ? width - NEIGHBOR_BITS : 0);
                    }
                }
                use_shape_prefix = prefix_cost + 1 < literal && prefix_cost <= neighbor_cost;
                use_nearby = !use_shape_prefix && neighbor_cost + 1 < literal;
                rsvc_pack_binary(bits, &position, use_shape_prefix || use_nearby, 1);
                if (use_shape_prefix || use_nearby)
                    rsvc_pack_binary(bits, &position, use_shape_prefix, 1);
            } else {
                use_shape_prefix = prefix_cost < literal;
                rsvc_pack_binary(bits, &position, use_shape_prefix, 1);
            }
        } else
#endif
        {
            use_nearby = choose_nearby_shapes(frames, mode, weights, first, second, rank);
            rsvc_pack_binary(bits, &position, use_nearby, 1);
        }
    }
    unsigned fine_position[FRAMES] = {0};
#ifdef BLOCK_DECODED_RERANK
    unsigned coarse_position[FRAMES] = {0};
#endif
    for (int i = 0; i < FRAMES; i++) {
        if (skips_spectrum(frames + i))
            continue;
#ifdef BLOCK_SHAPE_PREFIX
        if (use_shape_prefix) {
            write_shape_symbol(bits, &position, shape_entries[i].coarse, frames[i].first);
            write_shape_symbol(bits, &position, shape_entries[i].fine, frames[i].second);
            continue;
        }
#endif
        const struct spectral_codebook *books = shape_books(frames + i, mode);
        const int short_index = use_nearby && rank[i] >= 0;
        if (use_nearby && i && short_index_allowed(frames + i, mode))
            rsvc_pack_binary(bits, &position, short_index, 1);
        if (short_index && mode == COARSE_CONTEXT_RANKED)
            rsvc_pack_binary(bits, &position, rank[i] >= 4, 1);
        const int coarse_width = short_index ? rank_width(mode, rank[i]) : books[0].log2m;
#ifdef BLOCK_DECODED_RERANK
        if (voiced_index_search(mode)) {
            coarse_position[i] = position;
            position += coarse_width;
        } else
#endif
            rsvc_pack_binary(bits, &position, short_index ? rank[i] : frames[i].first, coarse_width);
        fine_position[i] = position;
        position += books[1].log2m;
    }

#ifdef BLOCK_PROJECTED_SHAPE
    if (quarter_trace && mode == COARSE_GAIN_PROJECTED_UNVOICED_24 && !projected_refinement_trace) {
        for (int i = 0; i < FRAMES; i++) {
            const struct frame *frame = frames + i;
            if (frame->voiced)
                continue;
            float expanded[SHAPE_DIM], residual[SHAPE_DIM];
            const float *coarse = coarse_codeword(shape_books(frame, mode), frame->first, expanded);
            for (int k = 0; k < SHAPE_DIM; k++)
                residual[k] = frame->shape[k] - coarse[k];
            const int transition = refinement_motion(frames, i) || (i + 1 < FRAMES && frames[i + 1].voiced);
            float row[2 + 24] = {frame->full_shape, transition};
            const struct projected_shape_book *book = &projected_shape_books[0][frame->full_shape];
            project_shape_residual(book, 24, residual, weights, row + 2);
            if (fwrite(row, sizeof *row, sizeof row / sizeof *row, quarter_trace) != sizeof row / sizeof *row)
                break;
        }
        return;
    }
#endif
    const int available = BLOCK_BITS - (int)position;
    int budget = available, profile = 0;
    if (mode == COARSE_GUIDED && available >= 8) {
        budget -= 2;
        profile = select_refinement_profile(frames, mode, refinement_limit(budget), weights);
        rsvc_pack_binary(bits, &position, profile, 2);
    }
    if (mode == COARSE_GAIN_JOINT_PROFILE && available >= 8) {
        budget -= 2;
        profile = select_joint_tail_profile(frames, mode, refinement_limit(budget), weights);
        rsvc_pack_binary(bits, &position, profile, 2);
    }
    const int quarter = quarter_target(frames, mode, budget);
    if (quarter >= 0)
        budget -= quarter_bits(mode);
    const int unvoiced_cue = unvoiced_cue_target(frames, mode, budget);
    if (unvoiced_cue >= 0) {
        const struct frame *frame = frames + unvoiced_cue / HOPS;
        const int hop = unvoiced_cue % HOPS;
        const int unvoiced = !(frame->observed_voicing & (1u << (hop - 1)));
        rsvc_pack_binary(bits, &position, unvoiced, 1);
        budget--;
    }
    struct timing_cue cues[MAX_TIMING_CUES];
    const int cue_count = timing_cues(frames, mode, budget, cues);
    for (int i = 0; i < cue_count; i++) {
        const struct timing_cue *cue = cues + i;
        rsvc_pack_binary(bits, &position, select_timing_code(frames, cue), cue->width);
        budget -= cue->width;
    }
#ifdef BLOCK_MIXED_EXCITATION
    const int excitation = excitation_target(frames, mode, budget);
    if (excitation >= 0) {
        rsvc_pack_binary(bits, &position, select_excitation(frames + excitation, mode), 2);
        budget -= 2;
    }
#endif
    int shape_width[FRAMES], gain_width[FRAMES];
    choose_spectral_motion(frames, mode);
    coarse_refinement_rates(frames, mode, refinement_limit(budget), profile, shape_width, gain_width);
    if (quarter_trace && joint_vector_mode(mode) && mode != COARSE_GAIN_SUBFRAME_PREDICT_TRACE) {
        for (int i = 0; i < FRAMES; i++) {
            const int motion = spectral_motion_refinement(mode) ? frames[i].refinement_group - 1 :
                                                                  refinement_motion(frames, i);
            float row[3 + SUBFRAME_DIM] = {frames[i].voiced, motion, shape_width[i]};
            joint_residual(frames + i, mode, row + 3);
            int count = 3 + SHAPE_DIM + 2;
            if (subframe_refinement(mode)) {
                subframe_residuals(frames + i, i, mode, row + count);
                count += 2 * SUBFRAME_BANDS;
            }
            if (fwrite(row, sizeof *row, (size_t)count, quarter_trace) != (size_t)count)
                break;
        }
        return;
    }
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (adaptive_bands)
            speech_band_weights(c2, frame, mode, weights, adapted);
#ifdef BLOCK_JOINT_VECTORS
        if (joint_vector_mode(mode)) {
            select_joint_vector(frame, i, mode, shape_width[i], gain_width[i], weights);
            continue;
        }
#endif
        if (joint_tail_mode(mode)) {
            joint_tail_search(frame, mode, shape_width[i], gain_width[i], weights);
        } else {
            frame->refinement = select_refinement(frame, HYBRID_SHAPE, shape_width[i], adaptive_bands ? adapted : weights);
#ifdef BLOCK_GAIN_MATRIX
            if (gain_matrix_mode(mode))
                frame->gain_extra = select_matrix_gain_refinement(frame, mode, gain_width[i]);
            else
#endif
                frame->gain_extra = select_refinement(frame, HYBRID_GAIN, gain_width[i], weights);
        }
    }
    if (spectral_rerank_mode(mode))
        search_shape_indices(frames, mode, shape_width, weights);
    if (packet_shape_mode(mode))
        search_packet_shapes(frames, mode, shape_width, weights);
#ifdef BLOCK_DECODED_RERANK
    if (decoded_shape_search(mode))
        search_decoded_trajectory(c2, frames, mode, shape_width, gain_width, weights);
    if (voiced_index_search(mode)) {
        search_voiced_indices(c2, frames, mode, shape_width, gain_width, weights, rank, use_nearby);
        for (int i = 0; i < FRAMES; i++) {
            const struct frame *frame = frames + i;
            const int short_index = use_nearby && rank[i] >= 0;
            const int index = short_index ? neighbor_index_rank(coarse_neighbors(frame, mode), frame->first)
                                          : frame->first;
            assert(index >= 0);
            const int width = short_index ? rank_width(mode, rank[i]) : shape_books(frame, mode)[0].log2m;
            rsvc_pack_binary(bits, coarse_position + i, index, width);
        }
    }
#endif
    if (gain_refinement_search_mode(mode))
        search_gain_refinements(frames, gain_targets, gain_width);
#ifdef BLOCK_JOINT_VECTORS
    if (quarter_trace && mode == COARSE_GAIN_SUBFRAME_PREDICT_TRACE) {
        trace_subframe_predictor(c2, frames, mode, shape_width, gain_width, quarter_trace);
        return;
    }
#endif
    int quarter_hint = 0;
    if (quarter >= 0) {
        quarter_hint = mode == COARSE_QUARTER_RETIME
            ? select_retimed_shape(frames, quarter / 2, shape_width, weights)
            : select_quarter_hint(c2, frames, shape_width, gain_width, mode, quarter, quarter_trace);
    }
    for (int i = 0; i < FRAMES; i++) {
#ifdef BLOCK_SHAPE_PREFIX
        if (use_shape_prefix)
            break;
#endif
        if (skips_spectrum(frames + i))
            continue;
        const struct spectral_codebook *books = shape_books(frames + i, mode);
        rsvc_pack_binary(bits, fine_position + i, frames[i].second, books[1].log2m);
    }
    if (quarter >= 0)
        rsvc_pack_binary(bits, &position, quarter_hint, quarter_bits(mode));
    for (int i = 0; i < FRAMES; i++) {
        if (shape_width[i])
            rsvc_pack_binary(bits, &position, frames[i].refinement, shape_width[i]);
        if (gain_width[i])
            rsvc_pack_binary(bits, &position, frames[i].gain_extra, gain_width[i]);
    }
    assert(position <= BLOCK_BITS);
    while (position < BLOCK_BITS)
        rsvc_pack_binary(bits, &position, 0, 1);
}

static int unpack_coarse_block(const unsigned char bits[BLOCK_BYTES], struct frame frames[FRAMES],
                                enum Allocation mode, int shape_width[FRAMES], int gain_width[FRAMES])
{
    unsigned position = 0;
    const int compressed = read_prefix_parameters(bits, &position, frames, mode);
    if (compressed < 0)
        return 0;
    choose_shape_rates(frames, mode, compressed);
#ifdef BLOCK_QUIET_SHAPES
    choose_quiet_shapes(frames, mode, compressed);
#endif
    choose_fine_groups(frames, mode, compressed);
    choose_refinement_group(frames, mode);
    int use_nearby = neighbor_signal_present(frames, compressed, mode, position)
        ? read_field(bits, &position, 1) : 0;
    if (use_nearby < 0)
        return 0;
#ifdef BLOCK_SHAPE_PREFIX
    int use_shape_prefix = use_nearby && shape_prefix_mode(mode);
    if (use_shape_prefix && mode == COARSE_GAIN_SHAPE_PREFIX_CHOICE) {
        use_shape_prefix = read_field(bits, &position, 1);
        if (use_shape_prefix < 0)
            return 0;
        use_nearby = !use_shape_prefix;
    }
#endif
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (skips_spectrum(frame))
            continue;
#ifdef BLOCK_SHAPE_PREFIX
        if (use_shape_prefix) {
            if (!read_shape_prefix(bits, &position, frame, i ? frame - 1 : NULL, mode))
                return 0;
            continue;
        }
#endif
        const struct spectral_codebook *books = shape_books(frame, mode);
        int short_index = 0;
        if (use_nearby && i && short_index_allowed(frame, mode))
            short_index = read_field(bits, &position, 1);
        if (short_index < 0)
            return 0;
        const int tier = short_index && mode == COARSE_CONTEXT_RANKED
            ? read_field(bits, &position, 1) : 1;
        if (tier < 0)
            return 0;
        const int index = read_field(bits, &position, short_index ? (tier ? NEIGHBOR_BITS : 2) : books[0].log2m);
        frame->second = read_field(bits, &position, books[1].log2m);
        if (index < 0 || frame->second < 0)
            return 0;
        frame->first = short_index ? coarse_neighbors(frame, mode)[index] : index;
    }
#ifdef BLOCK_PACKET_PREDICTION
    apply_packet_spectrum_prediction(frames, mode, NULL);
#endif
    int budget = BLOCK_BITS - (int)position, profile = 0;
    if ((mode == COARSE_GUIDED || mode == COARSE_GAIN_JOINT_PROFILE) && budget >= 8) {
        profile = read_field(bits, &position, 2);
        budget -= 2;
    }
    if (budget < 0 || profile < 0)
        return 0;
    const int quarter = quarter_target(frames, mode, budget);
    if (quarter >= 0) {
        const int hint = read_field(bits, &position, quarter_bits(mode));
        if (hint < 0)
            return 0;
        frames[quarter / 2].quarter_gap = quarter % 2 + 1;
        frames[quarter / 2].wave_hint = hint;
        budget -= quarter_bits(mode);
    }
    const int unvoiced_cue = unvoiced_cue_target(frames, mode, budget);
    if (unvoiced_cue >= 0) {
        const int unvoiced = read_field(bits, &position, 1);
        if (unvoiced < 0)
            return 0;
        if (unvoiced)
            frames[unvoiced_cue / HOPS].unvoiced_hop = unvoiced_cue % HOPS;
        budget--;
    }
    struct timing_cue cues[MAX_TIMING_CUES];
    const int cue_count = timing_cues(frames, mode, budget, cues);
    for (int i = 0; i < cue_count; i++) {
        const struct timing_cue *cue = cues + i;
        const int code = read_field(bits, &position, cue->width);
        if (code < 0)
            return 0;
        apply_timing_code(frames, cue, code);
        budget -= cue->width;
    }
#ifdef BLOCK_MIXED_EXCITATION
    const int excitation = excitation_target(frames, mode, budget);
    if (excitation >= 0) {
        const int hint = read_field(bits, &position, 2);
        if (hint < 0)
            return 0;
        frames[excitation].excitation = hint + 1;
        budget -= 2;
    }
#endif
    choose_spectral_motion(frames, mode);
    coarse_refinement_rates(frames, mode, refinement_limit(budget), profile, shape_width, gain_width);
    for (int i = 0; i < FRAMES; i++) {
        frames[i].refinement = read_field(bits, &position, shape_width[i]);
        frames[i].gain_extra = read_field(bits, &position, gain_width[i]);
        if (frames[i].refinement < 0 || frames[i].gain_extra < 0)
            return 0;
    }
    while (position < BLOCK_BITS) {
        if (read_field(bits, &position, 1) != 0)
            return 0;
    }
    return position == BLOCK_BITS;
}

#endif
