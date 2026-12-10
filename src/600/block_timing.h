/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_TIMING_H
#define CODEC2_BLOCK_TIMING_H

enum TimingKind { TIMING_TOGGLE, TIMING_BOUNDARY, TIMING_VOICING_GAP, TIMING_LEVEL };

struct timing_cue {
    enum TimingKind kind;
    int index, hop, width;
};

enum { MAX_TIMING_CUES = 2, TIMING_REFINEMENT_FLOOR = 3 };

static int timing_cues(const struct frame frames[FRAMES], enum Allocation mode, int bits,
                       struct timing_cue cues[MAX_TIMING_CUES])
{
    if (!timing_mode(mode) || bits <= TIMING_REFINEMENT_FLOOR)
        return 0;

    int count = 0, occupied = 0;
    const int simple_boundary = mode == COARSE_GAIN_TIMING_MIDDLE || mode == COARSE_GAIN_TIMING_EDGE;
    const int boundary_count = simple_boundary ? 2 :
        mode == COARSE_GAIN_TIMING_SEQUENCE || mode == COARSE_GAIN_TIMING_JOINT;
    const int boundary_width = simple_boundary ? 1 : 2;
    for (int n = 0; n < boundary_count && bits >= TIMING_REFINEMENT_FLOOR + boundary_width; n++) {
        int best = -1, best_score = INT_MIN, hop = 2;
        for (int i = 1; i < FRAMES; i++) {
            const struct frame *frame = frames + i, *prior = frame - 1;
            if (frame->voiced == prior->voiced || (occupied & (1 << i)))
                continue;
            const int left = block_gain_db10[prior->voiced][prior->gain][1];
            const int *gain = block_gain_db10[frame->voiced][frame->gain];
            const int first = abs(left - gain[0]), second = abs(gain[0] - gain[1]);
            const int peak = left > gain[1] ? left : gain[1];
            if (peak < 115)
                continue;
            const int score = 2 * gain[0] + peak + first + second;
            if (score > best_score) {
                best = i;
                best_score = score;
                hop = mode == COARSE_GAIN_TIMING_EDGE && first > second ? 1 : 2;
            }
        }
        if (best < 0)
            break;
        cues[count++] = (struct timing_cue){simple_boundary ? TIMING_TOGGLE : TIMING_BOUNDARY,
                                           best, hop, boundary_width};
        occupied |= 1 << best;
        bits -= boundary_width;
    }

    if (bits < TIMING_REFINEMENT_FLOOR + 2)
        return count;

    if (mode == COARSE_GAIN_TIMING_GAP) {
        int best = -1, best_score = 0;
        for (int i = 1; i < FRAMES; i++) {
            const struct frame *frame = frames + i, *prior = frame - 1;
            if (!frame->voiced || !prior->voiced)
                continue;
            const int left = block_gain_db10[1][prior->gain][1];
            const int *gain = block_gain_db10[1][frame->gain];
            const int flank = left < gain[1] ? left : gain[1];
            const int drop = flank - gain[0];
            const int score = drop * 4 + flank;
            if (flank >= 120 && drop >= 22 && score > best_score) {
                best = i;
                best_score = score;
            }
        }
        if (best >= 0)
            cues[count++] = (struct timing_cue){TIMING_VOICING_GAP, best, 0, 2};
    }

    if (mode == COARSE_GAIN_TIMING_LEVEL || mode == COARSE_GAIN_TIMING_JOINT) {
        int best = -1, best_hop = 0, best_score = 0;
        for (int i = 0; i < FRAMES; i++) {
            const struct frame *frame = frames + i;
            const int *gain = block_gain_db10[frame->voiced][frame->gain];
            const int first_hop = i ? 1 : 3;
            for (int hop = first_hop; hop < HOPS; hop += 2) {
                const struct frame *prior = hop == 1 ? frame - 1 : frame;
                const int left = hop == 1 ? block_gain_db10[prior->voiced][prior->gain][1] : gain[0];
                const int right = gain[hop / 2];
                const int peak = left > right ? left : right;
                const int motion = abs(left - right);
                const int transition = prior->voiced != frame->voiced;
                const int score = 3 * motion + peak + 55 * transition + 22 * !frame->voiced;
                if (peak >= 100 && motion >= 45 && score > best_score) {
                    best = i;
                    best_hop = hop;
                    best_score = score;
                }
            }
        }
        if (best >= 0)
            cues[count++] = (struct timing_cue){TIMING_LEVEL, best, best_hop, 2};
    }
    return count;
}

static int boundary_voicing(int left, int right, int boundary)
{
    int mask = 0;
    for (int hop = 1; hop < HOPS; hop++)
        mask |= (hop < boundary ? left : right) << (hop - 1);
    return mask;
}

static int timing_level_delta(int code)
{
    static const int adjustment[] = {0, -5, 4, 8};
    return adjustment[code];
}

static int select_timing_code(const struct frame frames[FRAMES], const struct timing_cue *cue)
{
    const struct frame *frame = frames + cue->index;
    const int observed = frame->observed_voicing & 7;
    if (cue->kind == TIMING_TOGGLE)
        return (observed >> (cue->hop - 1)) & 1;

    if (cue->kind == TIMING_LEVEL) {
        const int *gain = block_gain_db10[frame->voiced][frame->gain];
        const int left = cue->hop == 1 ? block_gain_db10[frame[-1].voiced][frame[-1].gain][1] : gain[0];
        const int right = gain[cue->hop / 2];
        const float difference = frame->quarter_level[cue->hop / 2] - 0.05f * (left + right);
        int best = 0;
        float error = fabsf(difference);
        for (int code = 1; code < 4; code++) {
            const float candidate = fabsf(difference - timing_level_delta(code)) + 0.6f;
            if (candidate < error) {
                best = code;
                error = candidate;
            }
        }
        return best;
    }

    const int left_voiced = frame[-1].voiced;
    const int ordinary = boundary_voicing(left_voiced, frame->voiced, 2);
    if (cue->kind == TIMING_VOICING_GAP) {
        if (observed == 7)
            return 0;
        if (!(observed & 2))
            return 2;
        return !(observed & 1) ? 1 : 3;
    }

    const float level[3] = {frame->quarter_level[0], frame->level[0], frame->quarter_level[1]};
    int best = 1;
    float least = INFINITY;
    for (int code = 0; code < 4; code++) {
        const int mask = boundary_voicing(left_voiced, frame->voiced, code + 1);
        const int differences = mask ^ observed;
        float error = mask == ordinary ? 0.0f : 0.30f;
        for (int hop = 0; hop < HOPS - 1; hop++) {
            if (differences & (1 << hop))
                error += 0.4f + fminf(1.6f, fmaxf(0.0f, (level[hop] - 3.0f) / 14.0f));
        }
        if (error < least) {
            best = code;
            least = error;
        }
    }
    return best;
}

static void apply_timing_code(struct frame frames[FRAMES], const struct timing_cue *cue, int code)
{
    struct frame *frame = frames + cue->index;
    if (cue->kind == TIMING_LEVEL) {
        frame->level_hop = cue->hop;
        frame->level_delta = timing_level_delta(code);
        return;
    }
    int mask = boundary_voicing(frame[-1].voiced, frame->voiced, 2);
    if (cue->kind == TIMING_TOGGLE) {
        const int bit = 1 << (cue->hop - 1);
        mask = (mask & ~bit) | (code ? bit : 0);
    } else if (cue->kind == TIMING_BOUNDARY) {
        mask = boundary_voicing(frame[-1].voiced, frame->voiced, code + 1);
    } else if (code) {
        mask &= ~(1 << (code - 1));
    }
    frame->voicing_mask = mask + 1;
}

#endif
