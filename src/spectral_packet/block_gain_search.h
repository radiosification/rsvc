#ifndef CODEC2_BLOCK_GAIN_SEARCH_H
#define CODEC2_BLOCK_GAIN_SEARCH_H

static float gain_gap_weight(const struct frame *frame, int gap, float left, float right)
{
    const int voiced = (frame->observed_voicing >> (2 * gap)) & 1;
    return (voiced ? 0.14f : 0.95f) + fminf(fabsf(right - left) / 28.0f, 0.55f);
}

static float squared_difference(float value, float target)
{
    const float difference = value - target;
    return difference * difference;
}

enum { GAIN_OPTIONS = 32 };

static void choose_gain_path(const struct frame frames[FRAMES], const float targets[FRAMES][2],
                             const float (*const levels[FRAMES])[2], const int counts[FRAMES],
                             float bit_cost, int result[FRAMES])
{
    uint8_t back[FRAMES][GAIN_OPTIONS] = {{0}};
    float accumulated[GAIN_OPTIONS] = {0};
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const struct frame *previous = i ? frame - 1 : frame;
        const float weight = gain_gap_weight(frame, 1, targets[i][0], targets[i][1]);
        const float crossing = i ? gain_gap_weight(frame, 0, targets[i - 1][1], targets[i][0]) : 0.0f;
        float next[GAIN_OPTIONS];
        for (int current = 0; current < counts[i]; current++) {
            const float *gain = levels[i][current];
            const float local = squared_difference(gain[0], targets[i][0]) +
                                1.5625f * squared_difference(gain[1], targets[i][1]) +
                                weight * squared_difference(0.5f * (gain[0] + gain[1]), frame->quarter_level[1]);
            float minimum = 0.0f;
            if (i) {
                minimum = INFINITY;
                for (int from = 0; from < counts[i - 1]; from++) {
                    const float left = levels[i - 1][from][1];
                    const float across = squared_difference(0.5f * (left + gain[0]), frame->quarter_level[0]);
                    const int width = bit_cost ? block_gain_words[previous->voiced][from][frame->voiced][current].width : 0;
                    const float cost = accumulated[from] + crossing * across + bit_cost * width;
                    if (cost < minimum) {
                        minimum = cost;
                        back[i][current] = from;
                    }
                }
            }
            next[current] = minimum + local;
        }
        memcpy(accumulated, next, counts[i] * sizeof *next);
    }
    int chosen = 0;
    for (int k = 1; k < counts[FRAMES - 1]; k++)
        if (accumulated[k] < accumulated[chosen])
            chosen = k;
    for (int i = FRAMES - 1; i >= 0; i--) {
        result[i] = chosen;
        chosen = back[i][chosen];
    }
}

static void search_gain_indices(struct frame frames[FRAMES], const float targets[FRAMES][2], float bit_cost)
{
    const float (*candidates[FRAMES])[2];
    int counts[FRAMES], result[FRAMES];
    for (int i = 0; i < FRAMES; i++) {
        candidates[i] = gain_trajectory32[frames[i].voiced];
        counts[i] = GAIN_OPTIONS;
    }
    choose_gain_path(frames, targets, candidates, counts, bit_cost, result);
    for (int i = 0; i < FRAMES; i++)
        frames[i].gain = result[i];
}

static void search_gain_refinements(struct frame frames[FRAMES], const float targets[FRAMES][2],
                                    const int widths[FRAMES])
{
    float values[FRAMES][1 << MAX_REFINEMENT][2];
    const float (*candidates[FRAMES])[2];
    int counts[FRAMES], result[FRAMES];
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        const float *base = gain_trajectory32[frame->voiced][frame->gain];
        const float *extra = widths[i] ? block_gain_refinements[frame->voiced][widths[i]] : NULL;
        candidates[i] = values[i];
        counts[i] = 1 << widths[i];
        for (int j = 0; j < counts[i]; j++)
            for (int k = 0; k < 2; k++)
                values[i][j][k] = base[k] + (extra ? extra[2 * j + k] : 0.0f);
    }
    choose_gain_path(frames, targets, candidates, counts, 0.0f, result);
    for (int i = 0; i < FRAMES; i++)
        frames[i].gain_extra = result[i];
}

#endif
