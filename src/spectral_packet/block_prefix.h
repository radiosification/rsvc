#ifndef CODEC2_BLOCK_PREFIX_H
#define CODEC2_BLOCK_PREFIX_H

struct prefix_word {
    uint16_t value;
    uint8_t width;
};

#include "block_prefix_tables.h"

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
    (void)mode;
    return block_gain_words[previous->voiced][previous->gain][current->voiced];
}

static const struct prefix_word *voicing_words(enum Allocation mode)
{
    (void)mode;
    return block_voice_words;
}

static const struct prefix_word *pitch_words(const struct frame frames[FRAMES], int i, enum Allocation mode)
{
    (void)mode;
    (void)frames;
    (void)i;
    return block_pitch_words;
}

static int pitch_change(const struct frame *previous, const struct frame *current)
{
    return (current->pitch - previous->pitch + 32) & 31;
}

static int use_prefix(const struct frame frames[FRAMES], enum Allocation mode)
{
    int raw = 6 * FRAMES;
    int encoded = 5 + FRAMES % 4;
    for (int i = 0; i + 4 <= FRAMES; i += 4)
        encoded += voicing_words(mode)[voicing_pattern(frames + i, 4)].width;
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        if (i)
            encoded += previous_gain_words(frames, i, mode)[frame->gain].width;
        if (frame->voiced) {
            raw += 5;
            encoded += i && frames[i-1].voiced
                ? pitch_words(frames, i, mode)[pitch_change(frame - 1, frame)].width : 5;
        }
    }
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
        if (i && compressed)
            write_word(bits, position, previous_gain_words(frames, i, mode)[frame->gain]);
        else
            rsvc_pack_binary(bits, position, frame->gain, 5);
    }
    for (int i = 0; i < FRAMES; i++) {
        const struct frame *frame = frames + i;
        if (!frame->voiced)
            continue;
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
        const int gain = compressed && i ? read_word(bits, position, previous_gain_words(frames, i, mode), 32)
                                        : read_field(bits, position, 5);
        if (gain < 0)
            return -1;
        frame->gain = gain;
    }
    for (int i = 0; i < FRAMES; i++) {
        struct frame *frame = frames + i;
        if (!frame->voiced)
            continue;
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
