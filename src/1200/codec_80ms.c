/* SPDX-License-Identifier: GPL-3.0-only */

#include "codec_kernels.h"

#include <assert.h>

enum {
    frames_per_packet = 4,
    packet_samples = frames_per_packet * frame_samples,
    packet_bytes = 12,
    pitch_bits = 6,
    pitch_delta_bits = 3,
    gain_bits = 5,
    gain_vector_bits = 9,
    lpc_stage_bits = 7,
    lpc_updates = 2,
    lpc_entries = 3 << lpc_stage_bits,
    bend_stage_bits = 8,
    bend_entries = 1 << bend_stage_bits,
    packet_envelope_bits = lpc_updates * (3 * lpc_stage_bits + 1) + 2 * bend_stage_bits,
};

_Static_assert(frames_per_packet + 2 * (pitch_bits + pitch_delta_bits) +
               gain_bits + gain_vector_bits + packet_envelope_bits ==
               8 * packet_bytes, "RSVC 1200 80 ms packet layout");

#include "pitch_grid.h"

#include <books_bend.h>
static const unsigned lpc_widths[] = {lpc_stage_bits, lpc_stage_bits, lpc_stage_bits};
#include <gain_v10.h>

enum { gain_shape_frames = frames_per_packet };

static const unsigned *stage_widths(bool endpoint)
{
    (void)endpoint;
    return lpc_widths;
}

static unsigned stage_count(bool endpoint)
{
    (void)endpoint;
    return sizeof lpc_widths / sizeof lpc_widths[0];
}

typedef struct {
    unsigned indices[4];
    unsigned extra;
    bool predictive;
    lpc_spectral_vector envelope;
} lpc_update;

typedef struct {
    lpc_spectral_vector envelope;
    uint32_t pitch;
    unsigned gain;
    bool voiced;
} synthesis_frame;

static unsigned reference_index(uint32_t pitch)
{
    for (unsigned i = 0; i + 1 < (1u << pitch_bits); ++i)
        if (2u * pitch <= reference_pitches[i] + reference_pitches[i + 1])
            return i;
    return (1u << pitch_bits) - 1;
}

#include "pitch_pairs.h"

static void pack_pitch(uint8_t *packet, unsigned *at, const frame_analysis frames[2])
{
    if (!frames[0].voiced && !frames[1].voiced)
        return;
    if (!frames[0].voiced || !frames[1].voiced) {
        rsvc_pack(packet, at, reference_index(frames[frames[1].voiced].pitch_wo), pitch_bits);
        return;
    }

    const int gain_difference = (int)frames[0].gain - (int)frames[1].gain;
    const int left_weight = 1 + (gain_difference > 11 ? 3 : gain_difference > 0 ? gain_difference / 4 : 0);
    const int right_weight = 1 + (gain_difference < -11 ? 3 : gain_difference < 0 ? -gain_difference / 4 : 0);
    const uint32_t left_scale = (uint32_t)((UINT64_C(1) << 44) / frames[0].pitch_wo);
    const uint32_t right_scale = (uint32_t)((UINT64_C(1) << 44) / frames[1].pitch_wo);
    unsigned best = 0;
    uint64_t best_error = UINT64_MAX;
    for (unsigned i = 0; i < 1u << (pitch_bits + pitch_delta_bits); ++i) {
        const int64_t error1 = (int32_t)(((uint64_t)pitch_pairs[i][1] * right_scale) >> 32) - 4096;
        const uint64_t right_error = (uint64_t)(4 * right_weight * error1 * error1);
        if (right_error >= best_error) {
            if (error1 > 0)
                break;
            continue;
        }
        const int64_t error0 = (int32_t)(((uint64_t)pitch_pairs[i][0] * left_scale) >> 32) - 4096;
        const int64_t slope_error = error1 - error0;
        const uint64_t error = right_error + (uint64_t)(4 * left_weight * error0 * error0 + slope_error * slope_error);
        if (error < best_error) {
            best_error = error;
            best = i;
        }
    }
    rsvc_pack(packet, at, best, pitch_bits + pitch_delta_bits);
}

static void unpack_pitch(const uint8_t *packet, unsigned *at, synthesis_frame frames[2])
{
    frames[0].pitch = frames[1].pitch = noise_grid_wo;
    if (!frames[0].voiced && !frames[1].voiced)
        return;
    if (!frames[0].voiced || !frames[1].voiced) {
        frames[frames[1].voiced].pitch = reference_pitches[rsvc_unpack(packet, at, pitch_bits)];
        return;
    }
    const unsigned pair = (unsigned)rsvc_unpack(packet, at, pitch_bits + pitch_delta_bits);
    frames[0].pitch = pitch_pairs[pair][0];
    frames[1].pitch = pitch_pairs[pair][1];
}

enum {
    pitch_anchor_bits = 7,
    pitch_contour_bits = 2 * (pitch_bits + pitch_delta_bits) - pitch_anchor_bits,
    pitch_intervals = (1 << pitch_anchor_bits) - 1,
    pitch_low_log = 101081,
    pitch_log_width = 12248,
};

#include "packet_pitch_contours.h"

static int pitch_anchor_log(unsigned anchor)
{
    return pitch_low_log + (anchor * pitch_log_width + pitch_intervals / 2) / pitch_intervals;
}

static void pack_pitch_contour(uint8_t *packet, unsigned *at, const frame_analysis frames[4])
{
    unsigned minimum_gain = frames[0].gain;
    for (unsigned i = 1; i < 4; ++i)
        if (frames[i].gain < minimum_gain)
            minimum_gain = frames[i].gain;
    int pitch[4], weights[4], weighted_sum = 0, total_weight = 0;
    for (unsigned i = 0; i < 4; ++i) {
        pitch[i] = (log2q(frames[i].pitch_wo) + 8) >> 4;
        const unsigned difference = (frames[i].gain - minimum_gain) / 4;
        weights[i] = 1 + (difference < 3 ? difference : 3);
        weighted_sum += weights[i] * pitch[i];
        total_weight += weights[i];
    }
    const int mean = (weighted_sum + total_weight / 2) / total_weight;
    const int estimate = ((mean - pitch_low_log) * pitch_intervals + pitch_log_width / 2) / pitch_log_width;
    const unsigned nearest = estimate <= 0 ? 0 : estimate >= pitch_intervals ? pitch_intervals : (unsigned)estimate;
    const unsigned first = nearest ? nearest - 1 : 0;
    const unsigned last = nearest == pitch_intervals ? pitch_intervals : nearest + 1;
    unsigned chosen_anchor = nearest, chosen_contour = 0;
    int64_t best = INT64_MAX;
    for (unsigned anchor = first; anchor <= last; ++anchor) {
        const int reference = pitch_anchor_log(anchor);
        const int target[4] = {pitch[0] - reference, pitch[1] - reference, pitch[2] - reference, pitch[3] - reference};
        for (unsigned row = 0; row < (1u << pitch_contour_bits); ++row) {
            const int16_t *values = packet_pitch_contours[row];
            int32_t previous = values[3] - target[3];
            int64_t loss = rsvc_mul_wide(4 * weights[3] * previous, previous);
            if (loss >= best) {
                if (previous > 0)
                    break;
                continue;
            }
            for (int i = 2; i >= 0; --i) {
                const int32_t delta = values[i] - target[i];
                const int32_t slope = delta - previous;
                loss += rsvc_mul_wide(4 * weights[i] * delta, delta) + rsvc_mul_wide(slope, slope);
                if (loss >= best)
                    break;
                previous = delta;
            }
            if (loss < best) {
                best = loss;
                chosen_anchor = anchor;
                chosen_contour = row;
            }
        }
    }
    rsvc_pack(packet, at, chosen_anchor, pitch_anchor_bits);
    rsvc_pack(packet, at, chosen_contour, pitch_contour_bits);
}

static void unpack_pitch_contour(const uint8_t *packet, unsigned *at, synthesis_frame frames[4])
{
    const unsigned anchor = rsvc_unpack(packet, at, pitch_anchor_bits);
    const unsigned row = rsvc_unpack(packet, at, pitch_contour_bits);
    const int reference = pitch_anchor_log(anchor);
    const uint32_t low = noise_grid_wo, high = noise_grid_wo + (127u * 7340032u + 2u) / 5u;
    for (unsigned i = 0; i < 4; ++i) {
        const uint32_t decoded = exp2q(16 * (reference + packet_pitch_contours[row][i]));
        frames[i].pitch = decoded < low ? low : decoded > high ? high : decoded;
    }
}

static unsigned clamp_gain(int gain)
{
    return gain < 0 ? 0 : gain > 31 ? 31 : (unsigned)gain;
}

static unsigned gain_reference(const frame_analysis frames[frames_per_packet])
{
    unsigned reference = frames[frames_per_packet - 1].gain;
    for (unsigned i = 0; i < frames_per_packet - 1; ++i)
        if (frames[i].gain > reference)
            reference = frames[i].gain;
    return reference;
}

static const int8_t (*gain_book(const bool voiced[frames_per_packet]))[frames_per_packet]
{
    const unsigned count = (unsigned)voiced[0] + voiced[1] + voiced[2] + voiced[3];
    return gain_shapes[count == 0 ? 0 : count == frames_per_packet ? 2 : 1];
}

static unsigned gain_vector(const frame_analysis frames[frames_per_packet], int reference,
                            const int8_t book[][frames_per_packet])
{
    unsigned targets[gain_shape_frames], weights[gain_shape_frames];
    for (unsigned i = 0; i < gain_shape_frames; ++i) {
        targets[i] = frames[i].gain;
        weights[i] = i && frames[i].gain > frames[i - 1].gain + 4 ? 2 : 1;
    }
    unsigned best = 0, best_error = UINT_MAX;
    for (unsigned k = 0; k < (1u << gain_vector_bits); ++k) {
        unsigned error = 0;
        for (unsigned i = 0; i < gain_shape_frames; ++i) {
            const int delta = (int)clamp_gain(reference + book[k][i]) - (int)targets[i];
            error += (unsigned)(delta * delta) * weights[i];
        }
        if (error < best_error) {
            best_error = error;
            best = k;
        }
    }
    return best;
}

static void decode_gains(unsigned gain[frames_per_packet], int reference, unsigned index,
                         const int8_t book[][frames_per_packet])
{
    for (unsigned i = 0; i < frames_per_packet; ++i)
        gain[i] = clamp_gain(reference + book[index][i]);
}

static unsigned spare_pitch_bits(bool first, bool second)
{
    return first && second ? 0 : first || second ? pitch_delta_bits : pitch_bits + pitch_delta_bits;
}

static void spectral_bonuses(const bool voiced[frames_per_packet], unsigned bonus[lpc_updates])
{
    bonus[0] = spare_pitch_bits(voiced[0], voiced[1]);
    bonus[1] = spare_pitch_bits(voiced[2], voiced[3]);
}

static const int16_t (*base_book(bool endpoint, bool voiced, bool predictive))[spectral_order]
{
    return bend_endpoint_books[endpoint][voiced][predictive];
}

static const int16_t (*bonus_book(bool endpoint, bool voiced, bool predictive,
                                unsigned bits))[spectral_order]
{
    if (bits == pitch_delta_bits)
        return bend_endpoint_extra_3[endpoint][voiced][predictive];
    return bend_endpoint_extra_9[endpoint][predictive];
}

static void refine_lpc(const frame_analysis *frame, lpc_update *update, bool endpoint,
                       unsigned bonus)
{
    lpc12_bound(update->envelope);
    lpc_spectral_vector residual;
    for (unsigned j = 0; j < spectral_order; ++j)
        residual[j] = frame->envelope[j] - update->envelope[j];
    if (bonus) {
        const int16_t (*book)[spectral_order] = bonus_book(endpoint, frame->voiced, update->predictive, bonus);
        update->extra = lpc12_search_weighted(residual, book, 1u << bonus, frame->weights);
        for (unsigned j = 0; j < spectral_order; ++j)
            update->envelope[j] += book[update->extra][j];
        lpc12_bound(update->envelope);
    }
}

enum { lpc_beam_size = 5, endpoint_choices = 3 };

enum { first_stage_shift = 6 };

static inline uint32_t first_stage_square(int32_t delta)
{
    /* Both LSF targets and seeds are in [0, 32000]. A signed 16-bit
     * codebook entry therefore keeps the magnitude below 65536. */
    return (uint32_t)delta * (uint32_t)delta;
}

/* Column extrema of the first-stage rows in books_bend.h. */
static const int16_t coarse_min[3][spectral_order] = {
    {1240, 1981, 3157, 4699, 6835, 8568, 11637, 13213, 15277, 18325, 22686, 25588},
    {-871, -1933, -4433, -5302, -4522, -4632, -4550, -5089, -4300, -4026, -2674, -3105},
    {-1943, -3122, -4700, -6512, -6197, -6116, -5177, -5116, -5333, -5495, -4547, -3937},
};
static const int16_t coarse_max[3][spectral_order] = {
    {4007, 9641, 12015, 14631, 16805, 18739, 20855, 22766, 24707, 26725, 28514, 30137},
    {1499, 3159, 5248, 6122, 5184, 5879, 4798, 5133, 4504, 4088, 2519, 1943},
    {3079, 7540, 9017, 11679, 7398, 7141, 7024, 7312, 6031, 4992, 4593, 3279},
};
enum { absolute_coarse, predictive_coarse, bend_coarse };

static bool coarse_score_fits(const lpc_spectral_vector target, const uint8_t weights[spectral_order],
                              unsigned group)
{
    uint64_t maximum = 0;
    for (unsigned j = 0; j < spectral_order; ++j) {
        const int distance_to_low = target[j] - coarse_min[group][j];
        const int distance_to_high = coarse_max[group][j] - target[j];
        const int distance = distance_to_low > distance_to_high ? distance_to_low : distance_to_high;
        maximum += (uint64_t)first_stage_square(distance) << weights[j];
    }
    return maximum < UINT32_MAX;
}

static inline uint32_t coarse_pair(const int32_t *target, const int16_t *row, const uint8_t *weight)
{
    return (first_stage_square(target[0] - row[0]) << weight[0]) +
           (first_stage_square(target[1] - row[1]) << weight[1]);
}

static void first_stage_word(unsigned indices[lpc_beam_size], const lpc_spectral_vector target,
                              const int16_t (*book)[spectral_order], unsigned entries,
                              const uint8_t weights[spectral_order])
{
    uint32_t scores[lpc_beam_size];
    for (unsigned i = 0; i < lpc_beam_size; ++i)
        scores[i] = UINT_MAX;
    for (unsigned i = 0; i < entries; ++i) {
        const int16_t *row = book[i];
        const uint32_t limit = scores[lpc_beam_size - 1];
        uint32_t score = coarse_pair(target, row, weights);
        if (score >= limit)
            continue;
        score += coarse_pair(target + 2, row + 2, weights + 2);
        if (score >= limit)
            continue;
        score += coarse_pair(target + 4, row + 4, weights + 4);
        if (score >= limit)
            continue;
        score += coarse_pair(target + 6, row + 6, weights + 6);
        if (score >= limit)
            continue;
        score += coarse_pair(target + 8, row + 8, weights + 8);
        if (score >= limit)
            continue;
        score += coarse_pair(target + 10, row + 10, weights + 10);
        if (score >= limit)
            continue;
        unsigned at = lpc_beam_size - 1;
        while (at && score < scores[at - 1]) {
            scores[at] = scores[at - 1];
            indices[at] = indices[at - 1];
            --at;
        }
        scores[at] = score;
        indices[at] = i;
    }
}

static void first_stage_candidates(unsigned indices[lpc_beam_size], const lpc_spectral_vector target,
                                   const int16_t (*book)[spectral_order], unsigned entries,
                                   const uint8_t weights[spectral_order], unsigned group)
{
#ifndef NDEBUG
    for (unsigned i = 0; i < entries; ++i)
        for (unsigned j = 0; j < spectral_order; ++j)
            assert(book[i][j] >= coarse_min[group][j] && book[i][j] <= coarse_max[group][j]);
#endif
    if (coarse_score_fits(target, weights, group)) {
        first_stage_word(indices, target, book, entries, weights);
        return;
    }
    uint64_t scores[lpc_beam_size];
    uint8_t shift[spectral_order];
    for (unsigned i = 0; i < lpc_beam_size; ++i)
        scores[i] = UINT64_MAX;
    for (unsigned j = 0; j < spectral_order; ++j)
        shift[j] = first_stage_shift - weights[j];
    uint32_t limit = UINT32_MAX;
    for (unsigned i = 0; i < entries; ++i) {
        const int16_t *row = book[i];
        uint32_t lower = 0;
        /* Rounding each term down gives a lower bound in a native word.
         * Rescore only the rows that can still enter the shortlist. */
        for (unsigned j = 0; j < spectral_order && lower <= limit; j += 2) {
            lower += first_stage_square(target[j] - row[j]) >> shift[j];
            lower += first_stage_square(target[j + 1] - row[j + 1]) >> shift[j + 1];
        }
        if (lower > limit)
            continue;
        uint64_t score = 0;
        for (unsigned j = 0; j < spectral_order; ++j)
            score += (uint64_t)first_stage_square(target[j] - row[j]) << weights[j];
        if (score >= scores[lpc_beam_size - 1])
            continue;
        unsigned at = lpc_beam_size - 1;
        while (at && score < scores[at - 1]) {
            scores[at] = scores[at - 1];
            indices[at] = indices[at - 1];
            --at;
        }
        scores[at] = score;
        indices[at] = i;
        if (scores[lpc_beam_size - 1] != UINT64_MAX)
            limit = (uint32_t)(scores[lpc_beam_size - 1] >> first_stage_shift);
    }
}

static unsigned quantize_options(const frame_analysis *frame, const lpc_spectral_vector seed,
                                 bool endpoint, bool predictive, unsigned bonus,
                                 lpc_update choices[endpoint_choices])
{
    const unsigned entries = 1u << lpc_stage_bits;
    const int16_t (*book)[spectral_order] = base_book(endpoint, frame->voiced, predictive);
    const int16_t (*fine)[spectral_order] = book + entries;
    lpc_spectral_vector target;
    for (unsigned j = 0; j < spectral_order; ++j)
        target[j] = frame->envelope[j] - seed[j];

    unsigned candidates[lpc_beam_size] = {0};
    first_stage_candidates(candidates, target, book, entries, frame->weights,
                           predictive ? predictive_coarse : absolute_coarse);
    uint64_t score[endpoint_choices];
    for (unsigned i = 0; i < endpoint_choices; ++i)
        score[i] = UINT64_MAX;
    for (unsigned i = 0; i < lpc_beam_size; ++i) {
        lpc_update trial = {.predictive = predictive};
        trial.indices[0] = candidates[i];
        const int16_t *coarse = book[trial.indices[0]];
        lpc_spectral_vector residual;
        for (unsigned j = 0; j < spectral_order; ++j)
            residual[j] = target[j] - coarse[j];
        trial.indices[1] = lpc12_search_weighted(residual, fine, entries, frame->weights);
        const int16_t *detail = fine[trial.indices[1]];
        for (unsigned j = 0; j < spectral_order; ++j)
            trial.envelope[j] = seed[j] + coarse[j] + detail[j];
        const int16_t (*last)[spectral_order] = fine + entries;
        for (unsigned j = 0; j < spectral_order; ++j)
            residual[j] -= detail[j];
        trial.indices[2] = lpc12_search_weighted(residual, last, entries, frame->weights);
        for (unsigned j = 0; j < spectral_order; ++j)
            trial.envelope[j] += last[trial.indices[2]][j];
        refine_lpc(frame, &trial, endpoint, bonus);
        const uint64_t error = lpc12_weighted_error(frame->envelope, trial.envelope, frame->weights);
        if (error >= score[endpoint_choices - 1])
            continue;
        unsigned at = endpoint_choices - 1;
        while (at && error < score[at - 1]) {
            if (score[at - 1] != UINT64_MAX)
                choices[at] = choices[at - 1];
            score[at] = score[at - 1];
            --at;
        }
        score[at] = error;
        choices[at] = trial;
    }
    const bool second = score[1] != UINT64_MAX && score[1] - score[0] <= score[0] * 480 / 1000;
    const bool third = second && (true) && score[2] != UINT64_MAX &&
                       score[2] - score[0] <= score[0] * 520 / 1000;
    return 1u + second + third;
}

static void pack_lpc(uint8_t *packet, unsigned *at, const lpc_update *update, bool endpoint,
                     unsigned bonus)
{
    const unsigned *widths = stage_widths(endpoint);
    const unsigned count = stage_count(endpoint);
    rsvc_pack(packet, at, update->predictive, 1);
    for (unsigned stage = 0; stage < count; ++stage)
        rsvc_pack(packet, at, update->indices[stage], widths[stage]);
    if (bonus)
        rsvc_pack(packet, at, update->extra, bonus);
}

static void unpack_lpc(const uint8_t *packet, unsigned *at, lpc_spectral_vector envelope,
                       const lpc_spectral_vector seed, bool endpoint, bool voiced, unsigned bonus)
{
    const bool predictive = rsvc_unpack(packet, at, 1) != 0;
    const unsigned *widths = stage_widths(endpoint);
    const unsigned count = stage_count(endpoint);
    const int16_t (*book)[spectral_order] = base_book(endpoint, voiced, predictive);
    if (predictive)
        memcpy(envelope, seed, sizeof(lpc_spectral_vector));
    else
        memset(envelope, 0, sizeof(lpc_spectral_vector));
    for (unsigned stage = 0; stage < count; ++stage) {
        const unsigned index = (unsigned)rsvc_unpack(packet, at, widths[stage]);
        for (unsigned j = 0; j < spectral_order; ++j)
            envelope[j] += book[index][j];
        book += 1u << widths[stage];
    }
    lpc12_bound(envelope);
    if (bonus) {
        const unsigned index = (unsigned)rsvc_unpack(packet, at, bonus);
        const int16_t *row = bonus_book(endpoint, voiced, predictive, bonus)[index];
        for (unsigned j = 0; j < spectral_order; ++j)
            envelope[j] += row[j];
        lpc12_bound(envelope);
    }
}

#include "lpc_bend.h"


static int32_t spectral_level(const lpc_spectral_vector envelope)
{
    uint32_t lsp[spectral_order];
    for (unsigned j = 0; j < spectral_order; ++j)
        lsp[j] = lsf_phase((unsigned)envelope[j]);
    int32_t lpc[spectral_order + 1], power[256];
    lsp_lpc(lsp, lpc);
    spectrum(lpc, NULL, NULL, power);
    int32_t level = -power[0];
    for (unsigned k = 2; k < 256; k += 2)
        level = logadd(level, -power[k]);
    return level;
}

static bool gain_uses_quiet_range(const bool voiced[frames_per_packet], unsigned i)
{
    return !voiced[i] && !(voiced[0] || voiced[1] || voiced[2] || voiced[3]);
}

static unsigned compensate_coded_gain(const frame_analysis frames[frames_per_packet],
                                      const lpc_spectral_vector decoded[frames_per_packet],
                                      const bool voiced[frames_per_packet], unsigned *reference,
                                      const int8_t book[][frames_per_packet], unsigned original,
                                      const int basis[2][3])
{
    unsigned cost[frames_per_packet][32];
    unsigned gain[frames_per_packet];
    decode_gains(gain, (int)*reference, original, book);
    uint64_t best_error = 0;
    for (unsigned i = 0; i < frames_per_packet; ++i) {
        const int32_t correction = spectral_level(frames[i].envelope) - spectral_level(decoded[i]);
        const bool quiet_range = gain_uses_quiet_range(voiced, i);
        const bool extended = quiet_range && frames[i].gain < quiet_gain_limit;
        const int shift = correction / (extended ? 600 + quiet_gain_extra_step / 57 : 600);
        const int delta = shift < -200 ? -200 : shift > 200 ? 200 : shift;
        const int32_t nominal = synthesis_gain_from_index(frames[i].gain, quiet_range);
        const int32_t fraction = (frames[i].gain_power - nominal) /
            (extended ? 266 + quiet_gain_extra_step / 128 : 266);
        const int subindex = fraction > 64 ? 64 : fraction < -64 ? -64 : fraction;
        const int target = (int)frames[i].gain * 128 + delta + subindex;
        const unsigned weight = 1 + (i && frames[i].gain > frames[i - 1].gain + 4);
        for (unsigned g = 0; g < 32; ++g) {
            const int error = (int)g * 128 - target;
            cost[i][g] = (unsigned)(error * error) * weight;
        }
        best_error += cost[i][gain[i]];
    }
    unsigned best = original;
    int best_reference = (int)*reference;
    const int nominal = best_reference;
    enum { reference_radius = 1 };
    for (int step = 0; step <= reference_radius; ++step) {
        for (int direction = -1; direction <= 1; direction += 2) {
            if (step == 0 && direction == 1)
                continue;
            const int trial = nominal + direction * step;
            if (trial < 0 || trial > 31)
                continue;
            unsigned trial_cost[frames_per_packet][32];
            /* The gain book stores offsets from the reference in [-31, 0]. */
            for (unsigned offset = 0; offset < 32; ++offset) {
                const unsigned g = clamp_gain(trial - (int)offset);
                for (unsigned i = 0; i < frames_per_packet; ++i)
                    trial_cost[i][offset] = cost[i][g];
            }
            for (unsigned row = 0; row < (1u << gain_vector_bits); ++row) {
                const int8_t *offset = book[row];
                assert(offset[0] >= -31 && offset[0] <= 0 && offset[1] >= -31 && offset[1] <= 0 &&
                       offset[2] >= -31 && offset[2] <= 0 && offset[3] >= -31 && offset[3] <= 0);
                const unsigned error = trial_cost[0][-offset[0]] + trial_cost[1][-offset[1]] +
                                       trial_cost[2][-offset[2]] + trial_cost[3][-offset[3]];
                if (error >= best_error)
                    continue;
                decode_gains(gain, trial, row, book);
                int trial_basis[2][3];
                bend_basis(trial_basis, voiced, gain);
                if (memcmp(trial_basis, basis, sizeof trial_basis) == 0) {
                    best_error = error;
                    best = row;
                    best_reference = trial;
                }
            }
        }
    }
    *reference = (unsigned)best_reference;
    return best;
}

static void encode_packet(rsvc1200_encoder *state, const frame_analysis frames[frames_per_packet],
                          uint8_t packet[packet_bytes])
{
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        voiced[i] = frames[i].voiced;
    unsigned at = 0;
    memset(packet, 0, packet_bytes);
    for (unsigned i = 0; i < frames_per_packet; ++i)
        rsvc_pack(packet, &at, voiced[i], 1);
    if (voiced[0] && voiced[1] && voiced[2] && voiced[3])
        pack_pitch_contour(packet, &at, frames);
    else {
        pack_pitch(packet, &at, frames);
        pack_pitch(packet, &at, frames + 2);
    }
    unsigned reference = gain_reference(frames);
    unsigned gain_position = at;
    at += gain_bits + gain_vector_bits;
    const int8_t (*book)[frames_per_packet] = gain_book(voiced);
    const unsigned gains = gain_vector(frames, (int)reference, book);

    unsigned gain[frames_per_packet];
    int basis[2][3];
    decode_gains(gain, (int)reference, gains, book);
    bend_basis(basis, voiced, gain);
    unsigned bonus[lpc_updates];
    spectral_bonuses(voiced, bonus);
    lpc_spectral_vector final[frames_per_packet];
    encode_bend(state, frames, bonus, basis, packet, &at, final);
    const unsigned corrected = compensate_coded_gain(frames, final, voiced, &reference, book, gains, basis);
    rsvc_pack(packet, &gain_position, reference, gain_bits);
    rsvc_pack(packet, &gain_position, corrected, gain_vector_bits);
}

static void unpack_frames(rsvc1200_decoder *state, const uint8_t packet[packet_bytes],
                          synthesis_frame frames[frames_per_packet])
{
    unsigned at = 0;
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        frames[i].voiced = voiced[i] = rsvc_unpack(packet, &at, 1) != 0;
    if (voiced[0] && voiced[1] && voiced[2] && voiced[3])
        unpack_pitch_contour(packet, &at, frames);
    else {
        unpack_pitch(packet, &at, frames);
        unpack_pitch(packet, &at, frames + 2);
    }
    const int reference = rsvc_unpack(packet, &at, gain_bits);
    const unsigned gains = (unsigned)rsvc_unpack(packet, &at, gain_vector_bits);
    unsigned gain[frames_per_packet];
    decode_gains(gain, reference, gains, gain_book(voiced));
    for (unsigned i = 0; i < frames_per_packet; ++i)
        frames[i].gain = gain[i];

    int basis[2][3];
    bend_basis(basis, voiced, gain);
    unsigned bonus[lpc_updates];
    spectral_bonuses(voiced, bonus);
    unpack_bend(state, packet, &at, frames, bonus, basis);
}

void rsvc1200_encoder_init(rsvc1200_encoder *state)
{
    rsvc_init_encoder(state, lpc_endpoint_mean);
}

void rsvc1200_decoder_init(rsvc1200_decoder *state)
{
    rsvc_init_decoder(state, lpc_endpoint_mean);
}

void rsvc1200_encode(rsvc1200_encoder *state, uint8_t *packet, const int16_t *pcm)
{
    frame_analysis frames[frames_per_packet];
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i) {
        frames[i] = analyze_frame(state, pcm + i * frame_samples);
        voiced[i] = frames[i].voiced;
    }
    for (unsigned i = 0; i < frames_per_packet; ++i)
        if (gain_uses_quiet_range(voiced, i) && frames[i].gain <= quiet_gain_limit)
            frames[i].gain = quantize_quiet_gain(frames[i].gain_power);
    encode_packet(state, frames, packet);
}

static void limit_output_peaks(int16_t pcm[packet_samples])
{
    for (int i = 1; i < packet_samples - 1; ++i) {
        const int32_t before = pcm[i - 1], after = pcm[i + 1], center = pcm[i];
        const int32_t left = center - before, right = center - after;
        const int32_t rise = left < 0 ? -left : left;
        const int32_t fall = right < 0 ? -right : right;
        const int32_t rebound = rise < fall ? rise : fall;
        const int32_t shoulders = before > after ? before - after : after - before;
        if ((left <= 0) != (right <= 0) || rebound < 220 || shoulders * 3 > 2 * rebound)
            continue;
        const int first = i > 60 ? i - 60 : 0;
        const int last = i + 60 < packet_samples ? i + 60 : packet_samples - 1;
        uint64_t power = 0;
        for (int j = first + 1; j <= last; ++j) {
            const int64_t slope = pcm[j] - pcm[j - 1];
            power += (uint64_t)(slope * slope);
        }
        power -= (uint64_t)rise * rise + (uint64_t)fall * fall;
        const uint32_t gradient = rsvc_isqrt32((uint32_t)(power / (last - first - 2)));
        const int32_t allowed = (int32_t)((gradient < 16 ? 16 : gradient) * 535 / 100);
        if (rebound > allowed) {
            const int32_t excess = rebound - allowed;
            pcm[i] = (int16_t)(center + (left < 0 ? excess : -excess));
        }
    }
}

enum { residual_features = 11 };

static void interior_residual_features(int32_t x[residual_features], const synthesis_frame frames[frames_per_packet],
                                       unsigned row, unsigned index)
{
    const synthesis_frame *frame = frames + row, *left = frame - 1, *right = frame + 1;
    const lpc_spectral_vector *envelope = &frame->envelope;
    const int32_t middle = (*envelope)[index];
    const int32_t lower = index ? (*envelope)[index - 1] : 0;
    const int32_t upper = index + 1 < spectral_order ? (*envelope)[index + 1] : 32000;
    x[0] = 256;
    x[1] = (middle - (int32_t)(index + 1) * 2460) / 16;
    x[2] = (middle - left->envelope[index]) / 8;
    x[3] = (right->envelope[index] - middle) / 8;
    x[4] = (middle - lower - 2400) / 8;
    x[5] = (upper - middle - 2400) / 8;
    x[6] = ((int32_t)frame->gain - 16) * 16;
    x[7] = ((int32_t)frame->gain - (int32_t)left->gain) * 24;
    x[8] = ((int32_t)right->gain - (int32_t)frame->gain) * 24;
    x[9] = ((int32_t)left->voiced - (int32_t)frame->voiced) * 256;
    x[10] = ((int32_t)right->voiced - (int32_t)frame->voiced) * 256;
    for (int i = 1; i < residual_features; ++i)
        x[i] = x[i] < -640 ? -640 : x[i] > 640 ? 640 : x[i];
}

static const int16_t lsf_residual[2][spectral_order][residual_features] = {
    {
        {-4, -7, -16, 20, -15, -1, 10, 31, -54, 0, -8},
        {-11, -16, -5, -3, 9, -3, 9, 45, -90, -14, -2},
        {-2, 0, 14, -29, -3, 6, -1, 3, -47, -27, 7},
        {10, 7, 9, -37, 0, 7, -6, 28, -63, -17, 3},
        {-5, -7, -11, -13, -7, 19, 2, 46, -111, -16, 11},
        {-7, 5, -1, -28, -14, 17, -6, 19, -70, -24, 10},
        {-5, 1, 5, -37, -11, 25, -3, 16, -50, -13, -5},
        {2, 9, -4, -25, -16, 20, -5, 10, -27, -3, 3},
        {1, 4, 0, -23, -9, 23, -1, 27, -46, -11, -4},
        {-8, -2, 4, -14, -13, 10, -3, 21, -26, -10, 1},
        {-6, 0, -4, 0, -11, 14, 4, 3, 7, -6, -6},
        {-7, -5, 0, 34, -3, 9, -7, -9, 23, -12, -10},
    },
    {
        {-6, -7, -13, 37, -14, -5, 10, 50, -33, 8, -6},
        {-13, -23, 8, 37, 6, -3, 10, 80, -58, 14, -22},
        {-3, -6, 50, -9, 0, 2, -2, 45, -18, 21, -30},
        {11, 5, 72, 10, -4, 8, -8, 55, -26, 54, -23},
        {-10, -14, 47, 10, -9, 14, 5, 77, -56, 37, -15},
        {-9, 0, 42, 5, -14, 16, -3, 41, -21, 29, -21},
        {-11, -7, 53, 4, -12, 18, 3, 24, -8, 20, -19},
        {-5, 3, 44, 8, -20, 18, 2, 13, -3, 28, -17},
        {-1, 2, 36, 5, -8, 24, -1, 31, -20, 17, -19},
        {-7, 2, 31, 2, -11, 16, -4, 15, -3, 14, -21},
        {-8, -1, 27, 1, -13, 11, -2, 7, -2, 12, -15},
        {-7, -4, -1, -1, -10, 9, -8, -19, 15, 9, -15},
    },
};

void rsvc1200_decode(rsvc1200_decoder *state, int16_t *pcm, const uint8_t *packet)
{
    synthesis_frame frames[frames_per_packet];
    unpack_frames(state, packet, frames);
    bool voiced[frames_per_packet];
    for (unsigned i = 0; i < frames_per_packet; ++i)
        voiced[i] = frames[i].voiced;
    lpc_spectral_vector corrected[2];
    for (unsigned i = 1; i <= 2; ++i) {
        memcpy(corrected[i - 1], frames[i].envelope, sizeof corrected[0]);
        if (!frames[i].voiced)
            continue;
        for (unsigned k = 0; k < spectral_order; ++k) {
            int32_t features[residual_features], delta = 0;
            interior_residual_features(features, frames, i, k);
            for (unsigned j = 0; j < residual_features; ++j)
                delta += lsf_residual[i - 1][k][j] * features[j];
            delta /= 256;
            corrected[i - 1][k] += delta < -170 ? -170 : delta > 170 ? 170 : delta;
        }
        lpc12_bound(corrected[i - 1]);
    }
    memcpy(frames[1].envelope, corrected[0], sizeof corrected[0]);
    memcpy(frames[2].envelope, corrected[1], sizeof corrected[1]);

    for (unsigned i = 0; i < frames_per_packet; ++i) {
        const synthesis_frame *frame = &frames[i];
        const synthesis_frame *next = i + 1 < frames_per_packet ? frame + 1 : NULL;
        const uint32_t following_pitch = next && next->voiced ? next->pitch : 0;
        synthesize_frame(state, frame->envelope, frame->pitch, following_pitch, frame->gain,
                         gain_uses_quiet_range(voiced, i), frame->voiced, pcm + i * frame_samples);
    }
    limit_output_peaks(pcm);
}
