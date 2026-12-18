/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

#include "fixed_codec.h"
#include "rsvc.h"

enum { spectral_order = 12, midpoint_prefix_samples = 80 - 21 };

/* Shift the 5-bit log-power range up by 6 dB to avoid saturation on loud speech. */
enum { gain_headroom_q16 = 130624 };

static inline int32_t rsvc_gain_from_index(unsigned index)
{
    const int32_t uniform = -217706 + (int32_t)((index * 1088529u + 16) / 32) + gain_headroom_q16;
#ifndef RSVC1200_KERNELS
    /* Extend the quiet end of the high-rate quantizer. */
    static const int32_t extra[] = {158798, 81459, 36337};
    if (index < sizeof extra / sizeof extra[0])
        return uniform - extra[index];
#endif
    return uniform;
}

#ifdef RSVC1200_KERNELS
#define RSVC_CORE_INIT static
#else
#define RSVC_CORE_INIT

/* At the gain floor, a negative unvoiced correction would make steady
 * silence dip once per 20 ms packet, creating a 50 Hz pulse. */
static inline int32_t rsvc_midpoint_gain_target(int32_t previous, int32_t endpoint,
                                                int32_t measured, bool unvoiced)
{
    const int32_t target = measured - (previous + endpoint) / 2;
    if (unvoiced && target < 0 && previous == endpoint && endpoint == rsvc_gain_from_index(0))
        return 0;
    return target;
}

/* Interpolate earlier on a release and later on an attack. */
static inline int32_t rsvc_2400_midpoint_numerator(int32_t gain_delta)
{
    return gain_delta>3*34016?6:gain_delta< -3*34016?10:8;
}

typedef struct {
    unsigned pitch, gain, first_mask, last_mask;
    bool valid_lsp;
    uint8_t weights[spectral_order];
} rsvc_frame_parameters;

void rsvc_analyze_frame_20ms(rsvc_encoder *s, const int16_t *speech,
                             rsvc_frame_parameters *frame, int32_t target[spectral_order],
                             int16_t *midpoint_prefix);
#if !defined(RSVC_RATE) || RSVC_RATE == 3200 || RSVC_RATE == 2400
bool rsvc_analyze_midpoint_envelope(rsvc_encoder *s, const int16_t prefix[midpoint_prefix_samples],
                                    const rsvc_frame_parameters *frame, int32_t target[spectral_order],
                                    uint8_t weights[spectral_order], int32_t *log_gain);
#endif
bool rsvc_synthesize_frame_20ms(rsvc_decoder *s, int16_t *speech, unsigned pitch, unsigned gain,
                                unsigned first_mask, unsigned last_mask, const int32_t *midpoint,
                                int32_t gain_correction);
#endif

RSVC_CORE_INIT void rsvc_init_encoder(rsvc_encoder *s, const int16_t mean[spectral_order]);
RSVC_CORE_INIT void rsvc_init_decoder(rsvc_decoder *s, const int16_t mean[spectral_order]);
