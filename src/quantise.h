/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once
#include <stdint.h>

void rsvc_pack(uint8_t *bits, unsigned *at, unsigned field, unsigned width);
int rsvc_unpack(const uint8_t *bits, unsigned *at, unsigned width);

/* Raw packing also carries fragments of a field that was Gray-coded as a whole. */
void rsvc_pack_binary(uint8_t *bits, unsigned *at, unsigned field, unsigned width);
unsigned rsvc_unpack_binary(const uint8_t *bits, unsigned *at, unsigned width);

static inline unsigned rsvc_binary_to_gray(unsigned value)
{
 return value ^ (value >> 1);
}

static inline unsigned rsvc_gray_to_binary(unsigned gray)
{
 gray ^= gray >> 16;
 gray ^= gray >> 8;
 gray ^= gray >> 4;
 gray ^= gray >> 2;
 gray ^= gray >> 1;
 return gray;
}

static inline void rsvc_pack_pitch_gain(uint8_t *bits, unsigned *at, unsigned pitch, unsigned gain)
{
 rsvc_pack(bits, at, pitch, 7);
 rsvc_pack(bits, at, gain, 5);
}

static inline void rsvc_unpack_pitch_gain(const uint8_t *bits, unsigned *at,
                                          unsigned *pitch, unsigned *gain)
{
 *pitch = (unsigned)rsvc_unpack(bits, at, 7);
 *gain = (unsigned)rsvc_unpack(bits, at, 5);
}
