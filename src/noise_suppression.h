/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef RSVC_NOISE_SUPPRESSION_H
#define RSVC_NOISE_SUPPRESSION_H

#include "rsvc.h"

enum { noise_power_fraction_bits = 12,
       noise_first_bin = 24, noise_last_bin = 196 };

static uint32_t exp2q(int32_t x);

/* Smooth the coded residual power, then keep minima of 80 ms blocks. */
static inline uint32_t observe_noise_floor(rsvc_noise_floor *floor, uint32_t power)
{
    enum { frames_per_block = 4, block_count = 6, minimum_blocks = 3,
           activation_power_q12 = 515659 }; /* gain index 16 in linear Q12 */
    if (!floor->count && !floor->frame)
        floor->power = power;
    else if (power > floor->power)
        floor->power = (7 * floor->power + power + 4) / 8;
    else
        floor->power = (floor->power + power + 1) / 2;

    if (!floor->frame || floor->power < floor->minimum)
        floor->minimum = floor->power;
    uint32_t minimum = floor->minimum;
    for (unsigned i = 0; i < floor->count; ++i) {
        if (floor->blocks[i] < minimum)
            minimum = floor->blocks[i];
    }
    const bool ready = floor->count >= minimum_blocks;
    if (++floor->frame == frames_per_block) {
        floor->blocks[floor->head] = floor->minimum;
        if (++floor->head == block_count)
            floor->head = 0;
        if (floor->count < block_count)
            ++floor->count;
        floor->frame = 0;
    }
    return ready && minimum >= activation_power_q12 ? minimum : 0;
}

static inline int32_t noise_subtraction(uint32_t background_power_q12, int32_t gain)
{
    if (!background_power_q12)
        return 0;

    /* Apply the inverse envelope gain, keeping its binary shift separate
     * from the fractional reciprocal to retain precision across levels. */
    enum { reciprocal_bits = 29 };
    const int32_t shift = noise_power_fraction_bits + reciprocal_bits + (gain >> 16);
    const uint32_t reciprocal = exp2q(reciprocal_bits * 65536 - (gain & 65535));
    const uint64_t scaled = (uint64_t)background_power_q12 * reciprocal;
    const uint64_t noise = shift <= 0 ? UINT32_MAX : shift >= 64 ? 0 : scaled >> shift;
    return (int32_t)(noise > (1u << 20) ? (1u << 20) : noise);
}

static inline int32_t attenuate_noise_bin(int32_t power, int32_t remove)
{
    const int32_t floor = power / 4; /* Limit attenuation to 6 dB. */
    const int32_t reduced = power - remove;
    return reduced > floor ? reduced : floor;
}

#endif
