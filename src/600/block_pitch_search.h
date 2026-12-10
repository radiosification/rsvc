/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_PITCH_SEARCH_H
#define CODEC2_BLOCK_PITCH_SEARCH_H

static float pitch_deviation(float expected, float observed)
{
    const float error = fabsf(expected - observed);
    return error <= 2.5f ? error * error : 5.0f * error - 6.25f;
}

static float pitch_transition_error(const struct frame *frame, const struct frame *previous, int from, int current)
{
    float cost = 0.0f;
    for (int hop = 0; hop < HOPS - 1; hop++) {
        if (!(frame->observed_voicing & (1u << hop)))
            continue;
        float estimate;
        if (frame->voiced && previous->voiced) {
            estimate = 0.25f * ((3 - hop) * from + (hop + 1) * current);
        } else if (frame->voiced && hop >= 1) {
            estimate = current;
        } else if (previous->voiced && !hop) {
            estimate = from;
        } else {
            continue;
        }
        cost += 0.55f * pitch_deviation(estimate, frame->pitch_observations[hop]);
    }
    return cost;
}

static void search_pitch_indices(struct frame frames[FRAMES], float bit_cost)
{
    enum { steps = 32 };
    uint8_t back[FRAMES][steps] = {{0}};
    float accumulated[steps] = {0};
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const struct frame *previous = i ? frame - 1 : frame;
        const int current_count = frame->voiced ? steps : 1;
        const int previous_count = previous->voiced ? steps : 1;
        float next[steps];
        for (int current = 0; current < current_count; current++) {
            float best = 0.0f;
            if (i) {
                best = INFINITY;
                for (int from = 0; from < previous_count; from++) {
                    float cost = accumulated[from] + pitch_transition_error(frame, previous, from, current);
                    if (frame->voiced && previous->voiced) {
                        const int delta = (current - from + steps) & (steps - 1);
                        cost += bit_cost * block_pitch_words[delta].width;
                    }
                    if (cost < best) {
                        best = cost;
                        back[i][current] = from;
                    }
                }
            }
            if (frame->voiced)
                best += 1.5f * pitch_deviation(current, frame->pitch_observations[HOPS - 1]);
            next[current] = best;
        }
        memcpy(accumulated, next, current_count * sizeof *next);
    }
    int chosen = 0;
    if (frames[FRAMES - 1].voiced)
        for (int k = 1; k < steps; k++)
            if (accumulated[k] < accumulated[chosen])
                chosen = k;
    for (int i = FRAMES - 1; i >= 0; i--) {
        frames[i].pitch = chosen;
        chosen = back[i][chosen];
    }
}

static int search_endpoint_voicing(struct frame frames[FRAMES], int initial, float unvoiced_cost)
{
    int predecessor[FRAMES][2];
    float costs[2] = {INFINITY, INFINITY};
    costs[initial != 0] = 0.0f;
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        float next[2] = {INFINITY, INFINITY};
        for (int current = 0; current < 2; current++) {
            predecessor[i][current] = 0;
            if (current && !frame->observed_voicing)
                continue;
            for (int previous = 0; previous < 2; previous++) {
                float cost = costs[previous] + 0.35f * (current != frame->voiced);
                for (int hop = 0; hop < HOPS; hop++) {
                    const int predicted = hop ? current : previous;
                    const int observed = (frame->observed_voicing >> hop) & 1u;
                    if (predicted == observed)
                        continue;
                    const float level = (hop & 1) ? frame->level[hop / 2] : frame->quarter_level[hop / 2];
                    const float weight = fminf(1.5f, fmaxf(0.25f, 0.045f * (level + 12.0f)));
                    cost += weight * (observed ? 1.0f : unvoiced_cost);
                }
                if (cost < next[current]) {
                    next[current] = cost;
                    predecessor[i][current] = previous;
                }
            }
        }
        memcpy(costs, next, sizeof costs);
    }

    int chosen = costs[1] < costs[0];
    const int end = chosen;
    for (int i = FRAMES - 1; i >= 0; i--) {
        struct frame *frame = frames + i;
        if (chosen && !frame->voiced) {
            int latest = HOPS - 1;
            while (!(frame->observed_voicing & (1u << latest)))
                latest--;
            const float position = frame->pitch_observations[latest] + 0.5f;
            frame->pitch = (int)fminf(31.0f, fmaxf(0.0f, floorf(position)));
        } else if (!chosen) {
            frame->pitch = 0;
        }
        frame->voiced = chosen;
        chosen = predecessor[i][chosen];
    }
    return end;
}

#endif
