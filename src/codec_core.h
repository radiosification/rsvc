/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "fixed_codec.h"
#include "rsvc.h"

enum { spectral_order = 12, midpoint_prefix_samples = 80 - 21 };

/* Shift the five-bit log-power range up by 6 dB on both ends. */
enum { gain_headroom_q16 = 130624 };

static inline int32_t rsvc_gain_from_index(unsigned index)
{
    return -217706 + (int32_t)((index * 1088529u + 16) / 32) + gain_headroom_q16;
}

#ifdef RSVC1200_KERNELS
#define RSVC_CORE_INIT static
#else
#define RSVC_CORE_INIT

typedef struct {
    unsigned pitch, gain, first_mask, last_mask;
    bool valid_lsp;
    uint8_t weights[spectral_order];
} rsvc_frame_parameters;

void rsvc_analyze_frame_20ms(rsvc_encoder *s, const int16_t *speech,
                             rsvc_frame_parameters *frame, int32_t target[spectral_order],
                             int16_t *midpoint_prefix);
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
bool rsvc_analyze_midpoint_envelope(rsvc_encoder *s, const int16_t prefix[midpoint_prefix_samples],
                                    const rsvc_frame_parameters *frame, int32_t target[spectral_order],
                                    uint8_t weights[spectral_order]);
#endif
bool rsvc_synthesize_frame_20ms(rsvc_decoder *s, int16_t *speech, unsigned pitch, unsigned gain,
                                unsigned first_mask, unsigned last_mask, const int32_t *midpoint);
#endif

RSVC_CORE_INIT void rsvc_init_encoder(rsvc_encoder *s, const int16_t mean[spectral_order]);
RSVC_CORE_INIT void rsvc_init_decoder(rsvc_decoder *s, const int16_t mean[spectral_order]);
