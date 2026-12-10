/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_BLOCK_PREFIX_H
#define CODEC2_BLOCK_PREFIX_H

struct prefix_word {
    uint16_t value;
    uint8_t width;
};

#include "block_prefix_tables.h"
#ifdef BLOCK_REFIT_PREFIX
#include "block_refit_prefix_tables.h"
#endif

static void write_word(unsigned char bits[BLOCK_BYTES], unsigned *position, struct prefix_word word)
{
    rsvc_pack_binary(bits, position, word.value, word.width);
}

static int read_word(const unsigned char bits[BLOCK_BYTES], unsigned *position,
                     const struct prefix_word words[], int count)
{
    unsigned value = 0;
    for (int width = 1; width <= 16; width++) {
        const int bit = read_field(bits, position, 1);
        if (bit < 0)
            return -1;
        value = (value << 1) | (unsigned)bit;
        for (int i = 0; i < count; i++)
            if (words[i].width == width && words[i].value == value)
                return i;
    }
    return -1;
}

#ifdef BLOCK_JOINT_PITCH_GAIN
#include "block_joint_pitch_gain_tables.h"

static void set_joint_pitch_gain(struct frame *frame, unsigned index)
{
    frame->joint_pitch_gain = index;
    frame->pitch = joint_pitch_gain_pairs[index][0];
    frame->gain = joint_pitch_gain_pairs[index][1];
}
#endif

static int voicing_pattern(const struct frame frames[], int count)
{
    int pattern = 0;
    for (int i = 0; i < count; i++)
        pattern = 2 * pattern + frames[i].voiced;
    return pattern;
}

static const struct prefix_word *previous_gain_words(const struct frame frames[FRAMES], int i,
                                                    enum Allocation mode)
{
    const struct frame *current = frames + i, *previous = current - 1;
#ifdef BLOCK_REFIT_PREFIX
    const int context = 2 * (32 * previous->voiced + previous->gain) + current->voiced;
    if (mode == COARSE_PREFIX_REFIT)
        return refit_gain_words[context];
    if (mode == COARSE_PREFIX_CONTEXT) {
        const int following = i + 1 < FRAMES ? current[1].voiced : current->voiced;
        return context_gain_words[2 * context + following];
    }
#else
    (void)mode;
#endif
    return block_gain_words[previous->voiced][previous->gain][current->voiced];
}

static const struct prefix_word *voicing_words(enum Allocation mode)
{
#ifdef BLOCK_REFIT_PREFIX
    if (refit_prefix_mode(mode))
        return refit_voice_words;
#else
    (void)mode;
#endif
    return block_voice_words;
}

static const struct prefix_word *pitch_words(const struct frame frames[FRAMES], int i, enum Allocation mode)
{
#ifdef BLOCK_REFIT_PREFIX
    if (mode == COARSE_PREFIX_REFIT)
        return refit_pitch_words;
    if (mode == COARSE_PREFIX_CONTEXT) {
        int group = 0;
        if (i >= 2 && frames[i - 2].voiced) {
            const int change = frames[i - 1].pitch - frames[i - 2].pitch;
            group = change < -1 ? 2 : change > 1 ? 3 : 1;
        }
        return context_pitch_words[group];
    }
#else
    (void)mode;
    (void)frames;
    (void)i;
#endif
    return block_pitch_words;
}

static int pitch_change(const struct frame *previous, const struct frame *current)
{
    return (current->pitch - previous->pitch + 32) & 31;
}

#ifdef BLOCK_PITCH_TRIPLETS
#include "block_pitch_triplets.h"

enum { PITCH_TRIPLETS = sizeof pitch_triplet_delta / sizeof *pitch_triplet_delta };

static int pitch_triplet_present(const struct frame frames[FRAMES], enum Allocation mode)
{
    return FRAMES == 4 && pitch_triplet_mode(mode) && voicing_pattern(frames, FRAMES) == 15;
}

static int ordinary_pitch_cost(const struct frame frames[FRAMES])
{
    int cost = 0;
    for (int i = 1; i < FRAMES; i++)
        cost += block_pitch_words[pitch_change(frames + i - 1, frames + i)].width;
    return cost;
}

static int find_pitch_triplet(const struct frame frames[FRAMES])
{
    const int ordinary = ordinary_pitch_cost(frames);
    const int delta[3] = {pitch_change(frames, frames + 1), pitch_change(frames + 1, frames + 2),
                          pitch_change(frames + 2, frames + 3)};
    for (int i = 0; i < PITCH_TRIPLETS; i++)
        if (pitch_triplet_words[i].width < ordinary && pitch_triplet_delta[i][0] == delta[0] &&
            pitch_triplet_delta[i][1] == delta[1] && pitch_triplet_delta[i][2] == delta[2])
            return i;
    return -1;
}

#ifdef BLOCK_PITCH_MIXED_TABLE
static int mixed_pitch_symbol(const struct frame frames[FRAMES], int remaining[2], int *width)
{
    const int initial = pitch_change(frames, frames + 1);
    remaining[0] = pitch_change(frames + 1, frames + 2);
    remaining[1] = pitch_change(frames + 2, frames + 3);
    *width = pitch_mixed_words[initial].width + block_pitch_words[remaining[0]].width +
             block_pitch_words[remaining[1]].width;
    for (int i = 0; i < PITCH_TRIPLETS; i++)
        if (pitch_triplet_delta[i][0] == initial && pitch_triplet_delta[i][1] == remaining[0] &&
            pitch_triplet_delta[i][2] == remaining[1] && pitch_mixed_words[32 + i].width <= *width) {
            *width = pitch_mixed_words[32 + i].width;
            return 32 + i;
        }
    return initial;
}

static int read_mixed_pitch(const unsigned char bits[BLOCK_BYTES], unsigned *position,
                            struct frame frames[FRAMES])
{
    const int initial = read_field(bits, position, 5);
    const int word = read_word(bits, position, pitch_mixed_words, 32 + PITCH_TRIPLETS);
    if (initial < 0 || word < 0)
        return 0;
    frames[0].pitch = initial;
    for (int i = 1; i < 4; i++) {
        const int delta = word >= 32 ? pitch_triplet_delta[word - 32][i - 1] :
                          i == 1 ? word : read_word(bits, position, block_pitch_words, 32);
        if (delta < 0)
            return 0;
        frames[i].pitch = (frames[i - 1].pitch + delta) & 31;
    }
    return 1;
}
#endif

static void retarget_pitch_triplet(struct frame frames[FRAMES], enum Allocation mode)
{
    if (mode != COARSE_GAIN_PITCH_TRIPLET_NEAR || !pitch_triplet_present(frames, mode))
        return;
    const int initial_word = find_pitch_triplet(frames);
    const int ordinary = initial_word < 0 ? ordinary_pitch_cost(frames) : pitch_triplet_words[initial_word].width;
    int chosen[4];
    float best = 0.9f * ordinary;
    for (int word = 0; word < PITCH_TRIPLETS; word++) {
        const int length = pitch_triplet_words[word].width;
        const uint8_t *delta = pitch_triplet_delta[word];
        const int word_as_deltas = block_pitch_words[delta[0]].width + block_pitch_words[delta[1]].width +
                                   block_pitch_words[delta[2]].width;
        if (length + 2 > ordinary || length >= word_as_deltas)
            continue;
        for (int offset = -1; offset <= 1; offset++) {
            int candidate[4] = {frames[0].pitch + offset};
            if (candidate[0] < 0 || candidate[0] > 31)
                continue;
            int error = abs(offset);
            for (int i = 1; i < 4; i++) {
                candidate[i] = (candidate[i - 1] + pitch_triplet_delta[word][i - 1]) & 31;
                const int delta = abs(candidate[i] - frames[i].pitch);
                if (delta > 1) {
                    error = INT_MAX;
                    break;
                }
                error += delta;
            }
            const float cost = error + 0.9f * length;
            if (cost < best) {
                best = cost;
                memcpy(chosen, candidate, sizeof chosen);
            }
        }
    }
    if (best < 0.9f * ordinary)
        for (int i = 0; i < 4; i++)
            frames[i].pitch = chosen[i];
}
#endif

#include "fine_pitch_words.h"

static int fine_pitch_index(const struct frame *frame)
{
    return 2 * frame->pitch + frame->pitch_detail - 1;
}

static unsigned fine_pitch_bank(const struct frame frames[FRAMES], int i)
{
    return i >= 2 && frames[i - 2].voiced &&
           abs(fine_pitch_index(frames + i - 1) - fine_pitch_index(frames + i - 2)) >= 4;
}

static int fine_pitch_delta(const struct frame *previous, const struct frame *current)
{
    return (fine_pitch_index(current) - fine_pitch_index(previous) + 64) & 63;
}

static int use_prefix(const struct frame frames[FRAMES], enum Allocation mode)
{
    int raw = 6 * FRAMES;
    int encoded = 5 + FRAMES % 4;
    for (int i = 0; i + 4 <= FRAMES; i += 4)
        encoded += voicing_words(mode)[voicing_pattern(frames + i, 4)].width;
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
#ifdef BLOCK_JOINT_PITCH_GAIN
        if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN && frame->voiced) {
            raw += JOINT_PITCH_GAIN_BITS - 5;
            encoded += joint_pitch_gain_words[frame->joint_pitch_gain].width - (i == 0 ? 5 : 0);
            continue;
        }
#endif
        if (i)
            encoded += previous_gain_words(frames, i, mode)[frame->gain].width;
        if (frame->voiced) {
            raw += 5;
            /* Preserve the coarser raw header as a bounded fallback. */
            if (mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
                encoded += i && frames[i - 1].voiced
                    ? fine_pitch_words[fine_pitch_bank(frames, i)][fine_pitch_delta(frame - 1, frame)].width : 6;
                continue;
            }
            encoded += i && frames[i-1].voiced
                ? pitch_words(frames, i, mode)[pitch_change(frame - 1, frame)].width : 5;
        }
    }
#ifdef BLOCK_PITCH_TRIPLETS
    if (pitch_triplet_present(frames, mode)) {
#ifdef BLOCK_PITCH_MIXED_TABLE
        if (mode == COARSE_GAIN_PITCH_TRIPLET_MIXED) {
            int remaining[2], width;
            mixed_pitch_symbol(frames, remaining, &width);
            return encoded + width - ordinary_pitch_cost(frames) < raw;
        }
#endif
        const int word = find_pitch_triplet(frames);
        encoded++;
        if (word >= 0)
            encoded += pitch_triplet_words[word].width - ordinary_pitch_cost(frames);
    }
#endif
    return encoded < raw;
}

static void write_prefix_parameters(unsigned char bits[BLOCK_BYTES], unsigned *position,
                                     const struct frame frames[FRAMES], int compressed, enum Allocation mode)
{
    rsvc_pack_binary(bits, position, compressed, 1);
    for (int i = 0; i < FRAMES; i += 4) {
        const int count = FRAMES - i < 4 ? FRAMES - i : 4;
        const int pattern = voicing_pattern(frames + i, count);
        if (compressed && count == 4)
            write_word(bits, position, voicing_words(mode)[pattern]);
        else
            rsvc_pack_binary(bits, position, pattern, count);
    }
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
#ifdef BLOCK_JOINT_PITCH_GAIN
        if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN && frame->voiced) {
            if (compressed)
                write_word(bits, position, joint_pitch_gain_words[frame->joint_pitch_gain]);
            else
                rsvc_pack_binary(bits, position, frame->joint_pitch_gain, JOINT_PITCH_GAIN_BITS);
            continue;
        }
#endif
        if (i && compressed)
            write_word(bits, position, previous_gain_words(frames, i, mode)[frame->gain]);
        else
            rsvc_pack_binary(bits, position, frame->gain, 5);
    }
#ifdef BLOCK_JOINT_PITCH_GAIN
    if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN)
        return;
#endif
#ifdef BLOCK_PITCH_TRIPLETS
    if (compressed && pitch_triplet_present(frames, mode)) {
#ifdef BLOCK_PITCH_MIXED_TABLE
        if (mode == COARSE_GAIN_PITCH_TRIPLET_MIXED) {
            int remaining[2], width;
            const int symbol = mixed_pitch_symbol(frames, remaining, &width);
            rsvc_pack_binary(bits, position, frames[0].pitch, 5);
            write_word(bits, position, pitch_mixed_words[symbol]);
            if (symbol < 32)
                for (int i = 0; i < 2; i++)
                    write_word(bits, position, block_pitch_words[remaining[i]]);
            return;
        }
#endif
        const int word = find_pitch_triplet(frames);
        rsvc_pack_binary(bits, position, word >= 0, 1);
        if (word >= 0) {
            rsvc_pack_binary(bits, position, frames[0].pitch, 5);
            write_word(bits, position, pitch_triplet_words[word]);
            return;
        }
    }
#endif
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        if (!frame->voiced)
            continue;
        if (compressed && mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
            if (i && frames[i-1].voiced)
                write_word(bits, position, fine_pitch_words[fine_pitch_bank(frames, i)][fine_pitch_delta(frame - 1, frame)]);
            else
                rsvc_pack_binary(bits, position, fine_pitch_index(frame), 6);
            continue;
        }
        if (compressed && i && frames[i-1].voiced)
            write_word(bits, position, pitch_words(frames, i, mode)[pitch_change(frame - 1, frame)]);
        else
            rsvc_pack_binary(bits, position, frame->pitch, 5);
    }
}

static int read_prefix_parameters(const unsigned char bits[BLOCK_BYTES], unsigned *position,
                                  struct frame frames[FRAMES], enum Allocation mode)
{
    const int compressed = read_field(bits, position, 1);
    if (compressed < 0)
        return -1;
    for (int i = 0; i < FRAMES; i += 4) {
        const int count = FRAMES - i < 4 ? FRAMES - i : 4;
        const int pattern = compressed && count == 4 ? read_word(bits, position, voicing_words(mode), 16)
                                                     : read_field(bits, position, count);
        if (pattern < 0)
            return -1;
        for (int j = 0; j < count; j++)
            frames[i+j].voiced = (pattern >> (count - j - 1)) & 1;
    }
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
#ifdef BLOCK_JOINT_PITCH_GAIN
        if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN && frame->voiced) {
            const int index = compressed
                ? read_word(bits, position, joint_pitch_gain_words, 1 << JOINT_PITCH_GAIN_BITS)
                : read_field(bits, position, JOINT_PITCH_GAIN_BITS);
            if (index < 0)
                return -1;
            set_joint_pitch_gain(frame, index);
            continue;
        }
#endif
        const int gain = compressed && i ? read_word(bits, position, previous_gain_words(frames, i, mode), 32)
                                        : read_field(bits, position, 5);
        if (gain < 0)
            return -1;
        frame->gain = gain;
    }
#ifdef BLOCK_JOINT_PITCH_GAIN
    if (mode == COARSE_GAIN_PROJECTED_JOINT_PITCH_GAIN)
        return compressed;
#endif
#ifdef BLOCK_PITCH_TRIPLETS
    if (compressed && pitch_triplet_present(frames, mode)) {
#ifdef BLOCK_PITCH_MIXED_TABLE
        if (mode == COARSE_GAIN_PITCH_TRIPLET_MIXED)
            return read_mixed_pitch(bits, position, frames) ? compressed : -1;
#endif
        const int flag = read_field(bits, position, 1);
        if (flag < 0)
            return -1;
        if (flag) {
            const int initial = read_field(bits, position, 5);
            const int word = read_word(bits, position, pitch_triplet_words, PITCH_TRIPLETS);
            if (initial < 0 || word < 0)
                return -1;
            frames[0].pitch = initial;
            for (int i = 1; i < 4; i++)
                frames[i].pitch = (frames[i - 1].pitch + pitch_triplet_delta[word][i - 1]) & 31;
            return compressed;
        }
    }
#endif
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (!frame->voiced)
            continue;
        if (compressed && mode == COARSE_GAIN_PACKET_PREDICT_UNVOICED) {
            const bool follows_voice = i && frames[i-1].voiced;
            const int code = follows_voice ? read_word(bits, position, fine_pitch_words[fine_pitch_bank(frames, i)], 64)
                                           : read_field(bits, position, 6);
            if (code < 0)
                return -1;
            const int pitch = follows_voice ? (fine_pitch_index(frames + i - 1) + code) & 63 : code;
            frame->pitch = pitch >> 1;
            frame->pitch_detail = (pitch & 1) + 1;
            continue;
        }
        const int delta = compressed && i && frames[i-1].voiced;
        const int pitch = delta ? read_word(bits, position, pitch_words(frames, i, mode), 32)
                                : read_field(bits, position, 5);
        if (pitch < 0)
            return -1;
        frame->pitch = delta ? (frames[i-1].pitch + pitch) & 31 : pitch;
    }
    return compressed;
}

static void prefix_refinement_rates(const struct frame frames[FRAMES], enum Allocation mode, int total,
                                     int shape_width[FRAMES], int gain_width[FRAMES])
{
    enum { limit = FRAMES * MAX_REFINEMENT };
    int gain = 0;
    if (mode == ENTROPY_GAIN)
        gain = total < limit ? total : limit;
    else if (mode == ENTROPY_SPLIT || mode == ENTROPY_VOICING || mode == ENTROPY_MID_PITCH)
        gain = (total + 1) / 3;
    if (total - gain > limit)
        gain = total - limit;
    allocate_refinements(frames, mode, total - gain, -1, shape_width);
    allocate_refinements(frames, mode, gain, -1, gain_width);
}

static const float mid_pitch_scales[4] = {0.92f, 0.97f, 1.0f, 1.065f};

#endif
