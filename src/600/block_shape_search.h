/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_SHAPE_SEARCH_H
#define CODEC2_BLOCK_SHAPE_SEARCH_H

enum { SPECTRAL_CANDIDATES = 6 };

static void reconstructed_shape(const struct frame *frame, enum Allocation mode, int width,
                                float shape[SHAPE_DIM])
{
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM], fine_expanded[SHAPE_DIM];
    const float *first = coarse_codeword(books, frame->first, expanded);
    const float *second = fine_codeword(books + 1, frame, mode, fine_expanded);
    const float *refinement = width ? shape_refinement_book(frame, width) + SHAPE_DIM * frame->refinement : NULL;
    for (int k = 0; k < SHAPE_DIM; k++)
        shape[k] = first[k] + second[k] + (refinement ? refinement[k] : 0.0f);
}

static float candidate_shape_error(const struct frame frames[FRAMES], int index, enum Allocation mode,
                                   const float shape[SHAPE_DIM], const float previous[SHAPE_DIM],
                                   const float next[SHAPE_DIM], const float weights[SHAPE_DIM],
                                   const float temporal[3])
{
    const struct frame *frame = frames + index;
    float total = 0.0f;
    for (int k = 0; k < SHAPE_DIM; k++)
        total += weights[k] * weights[k] * squared_difference(shape[k], frame->shape[k]);
    if (mode != COARSE_SPECTRAL_TRAJECTORY)
        return total;

    for (int k = 0; k < GRID; k++) {
        const float middle = 1.25f * shape[k];
        const float end = shape[GRID + k];
        float interpolated = temporal[1] * squared_difference(0.5f * (middle + end), frame->quarter[1][k]);
        if (previous)
            interpolated += temporal[0] * squared_difference(0.5f * (previous[GRID + k] + middle), frame->quarter[0][k]);
        if (next)
            interpolated += temporal[2] * squared_difference(0.5f * (end + 1.25f * next[k]), frame[1].quarter[0][k]);
        total += weights[k] * weights[k] * interpolated;
    }
    return total;
}

static void shortlist_fine(const struct frame *frame, enum Allocation mode, float weights[SHAPE_DIM],
                           struct MBEST_LIST candidates[SPECTRAL_CANDIDATES])
{
    const struct spectral_codebook *books = shape_books(frame, mode);
    float expanded[SHAPE_DIM], residual[SHAPE_DIM];
    const float *first = coarse_codeword(books, frame->first, expanded);
    for (int k = 0; k < SHAPE_DIM; k++)
        residual[k] = frame->shape[k] - first[k];
    for (int j = 0; j < SPECTRAL_CANDIDATES; j++)
        candidates[j].error = INFINITY;
    struct MBEST fine = {.entries = SPECTRAL_CANDIDATES, .list = candidates};
    int indices[MBEST_STAGES] = {0};
    rsvc_spectral_search_weighted(books[1].cb, residual, weights, SHAPE_DIM, books[1].m, &fine, indices);
}

static void search_shape_indices(struct frame frames[FRAMES], enum Allocation mode, const int width[FRAMES],
                                 float weights[SHAPE_DIM])
{
    const int passes = mode == COARSE_SPECTRAL_TRAJECTORY ? 2 : 1;
    struct MBEST_LIST candidates[FRAMES][SPECTRAL_CANDIDATES];
    float decoded[FRAMES][SHAPE_DIM];
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        if (!width[i] && passes == 1)
            continue;
        shortlist_fine(frame, mode, weights, candidates[i]);
        reconstructed_shape(frame, mode, width[i], decoded[i]);
    }

    for (int pass = 0; pass < passes; pass++) {
        for (int step = 0; step < FRAMES; step++) {
            const int i = pass ? FRAMES - step - 1 : step;
            if (!width[i] && passes == 1)
                continue;
            struct frame *frame = frames + i;
            const float *previous = passes == 2 && i ? decoded[i - 1] : NULL;
            const float *next = passes == 2 && i + 1 < FRAMES ? decoded[i + 1] : NULL;
            const float temporal[3] = {
                previous ? 0.55f * gain_gap_weight(frame, 0, frame[-1].level[1], frame->level[0]) : 0.0f,
                0.55f * gain_gap_weight(frame, 1, frame->level[0], frame->level[1]),
                next ? 0.55f * gain_gap_weight(frame + 1, 0, frame->level[1], frame[1].level[0]) : 0.0f
            };
            float best = candidate_shape_error(frames, i, mode, decoded[i], previous, next, weights, temporal);
            struct frame proposed = *frame;
            for (int j = 0; j < SPECTRAL_CANDIDATES; j++) {
                proposed.second = candidates[i][j].index[0];
                for (int extra = 0; extra < 1 << width[i]; extra++) {
                    float shape[SHAPE_DIM];
                    proposed.refinement = extra;
                    reconstructed_shape(&proposed, mode, width[i], shape);
                    const float error = candidate_shape_error(frames, i, mode, shape, previous, next, weights, temporal);
                    if (error < best) {
                        best = error;
                        frame->second = proposed.second;
                        frame->refinement = extra;
                        memcpy(decoded[i], shape, sizeof shape);
                    }
                }
            }
        }
    }
}

enum { PACKET_SHAPE_STATES = 8 };

struct packet_shape_state {
    int fine, refinement;
    float cost, shape[SHAPE_DIM];
};

static float slope_error(const float reference[SHAPE_DIM], const float decoded[SHAPE_DIM],
                         const float weights[SHAPE_DIM])
{
    float error = 0.0f;
    for (int anchor = 0; anchor < 2; anchor++) {
        for (int bin = 4; bin < GRID - 2; bin++) {
            const int k = anchor * GRID + bin;
            const float reference_slope = reference[k + 1] - reference[k - 1];
            const float decoded_slope = decoded[k + 1] - decoded[k - 1];
            error += weights[k] * weights[k] * squared_difference(decoded_slope, reference_slope);
        }
    }
    return error;
}

static struct packet_shape_state packet_shape_candidate(const struct frame frames[FRAMES], int i,
                                                        enum Allocation mode, const struct frame *choice,
                                                        int width, const float weights[SHAPE_DIM])
{
    const struct frame *frame = frames + i;
    struct packet_shape_state state = {.fine = choice->second, .refinement = choice->refinement};
    const float temporal[] = {0.0f, 0.55f * gain_gap_weight(frame, 1, frame->level[0], frame->level[1]), 0.0f};
    reconstructed_shape(choice, mode, width, state.shape);
    state.cost = candidate_shape_error(frames, i, COARSE_SPECTRAL_TRAJECTORY, state.shape,
                                       NULL, NULL, weights, temporal);
    if (mode == COARSE_PACKET_SLOPES)
        state.cost += 0.28f * slope_error(frame->shape, state.shape, weights);
    return state;
}

static int packet_shape_shortlist(const struct frame frames[FRAMES], int i, enum Allocation mode,
                                  int width, float weights[SHAPE_DIM],
                                  struct packet_shape_state states[PACKET_SHAPE_STATES])
{
    const struct frame *frame = frames + i;
    states[0] = packet_shape_candidate(frames, i, mode, frame, width, weights);
    int count = 1;
    struct MBEST_LIST shortlist[SPECTRAL_CANDIDATES];
    shortlist_fine(frame, mode, weights, shortlist);
    struct frame proposed = *frame;
    for (int j = 0; j < SPECTRAL_CANDIDATES; j++) {
        proposed.second = shortlist[j].index[0];
        for (int k = 0; k < 1 << width; k++) {
            if (proposed.second == frame->second && k == frame->refinement)
                continue;
            proposed.refinement = k;
            const struct packet_shape_state candidate = packet_shape_candidate(frames, i, mode, &proposed,
                                                                              width, weights);
            int slot = count < PACKET_SHAPE_STATES ? count : PACKET_SHAPE_STATES - 1;
            if (count == PACKET_SHAPE_STATES && candidate.cost >= states[slot].cost)
                continue;
            while (slot > 1 && candidate.cost < states[slot - 1].cost) {
                states[slot] = states[slot - 1];
                slot--;
            }
            states[slot] = candidate;
            count += count < PACKET_SHAPE_STATES;
        }
    }
    return count;
}

static void search_packet_shapes(struct frame frames[FRAMES], enum Allocation mode,
                                 const int width[FRAMES], float weights[SHAPE_DIM])
{
    struct packet_shape_state states[FRAMES][PACKET_SHAPE_STATES];
    uint8_t predecessor[FRAMES][PACKET_SHAPE_STATES] = {{0}};
    float best[PACKET_SHAPE_STATES] = {0};
    int previous_count = 0;
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const int count = packet_shape_shortlist(frames, i, mode, width[i], weights, states[i]);
        float next[PACKET_SHAPE_STATES];
        for (int to = 0; to < count; to++) {
            float cost = 0.0f;
            if (i) {
                const float weight = 0.55f * gain_gap_weight(frame, 0, frame[-1].level[1], frame->level[0]);
                cost = INFINITY;
                for (int from = 0; from < previous_count; from++) {
                    float error = 0.0f;
                    for (int k = 0; k < GRID; k++) {
                        const float estimate = 0.5f * (states[i - 1][from].shape[GRID + k] +
                                                      1.25f * states[i][to].shape[k]);
                        error += weights[k] * weights[k] * squared_difference(estimate, frame->quarter[0][k]);
                    }
                    const float total = best[from] + weight * error;
                    if (total < cost) {
                        cost = total;
                        predecessor[i][to] = from;
                    }
                }
            }
            next[to] = states[i][to].cost + cost;
        }
        memcpy(best, next, count * sizeof *next);
        previous_count = count;
    }
    int chosen = 0;
    for (int k = 1; k < previous_count; k++)
        if (best[k] < best[chosen])
            chosen = k;
    for (int i = FRAMES - 1; i >= 0; i--) {
        frames[i].second = states[i][chosen].fine;
        frames[i].refinement = states[i][chosen].refinement;
        chosen = predecessor[i][chosen];
    }
}

#endif
