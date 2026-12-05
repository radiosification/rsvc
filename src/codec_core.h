/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "rsvc.h"

/* Keep transmit codebook search in SRAM on the radio to avoid competing
 * with its codebook reads on the flash bus. */
#if defined(__csky__)
#define M17_TX_HOT __attribute__((section(".m17_hot")))
#else
#define M17_TX_HOT
#endif

enum { spectral_order = 12 };

/* Shift the five-bit log-power range up by 6 dB on both ends. */
enum { gain_headroom_q16 = 130624 };

static inline int32_t rsvc_gain_from_index(unsigned index)
{
    return -217706 + (int32_t)((index * 1088529u + 16) / 32) + gain_headroom_q16;
}

typedef struct {
    unsigned pitch, gain, first_mask, last_mask;
    bool valid_lsp;
    uint8_t weights[spectral_order];
} rsvc_frame_parameters;

void rsvc_analyze_frame_20ms(rsvc_encoder *s, const int16_t *speech,
                             rsvc_frame_parameters *frame, int32_t target[spectral_order]);
bool rsvc_synthesize_frame_20ms(rsvc_decoder *s, int16_t *speech, unsigned pitch, unsigned gain,
                                unsigned first_mask, unsigned last_mask);

void rsvc_init_encoder(rsvc_encoder *s, const int16_t mean[spectral_order]);
void rsvc_init_decoder(rsvc_decoder *s, const int16_t mean[spectral_order]);
