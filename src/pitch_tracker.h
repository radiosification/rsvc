/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "rsvc.h"

#ifdef RSVC1200_KERNELS
#define RSVC_PITCH_API static
#else
#define RSVC_PITCH_API
#endif

enum { pitch_recovered = 2 };

typedef enum {
    RSVC_PITCH_AT_ENVELOPE,
    RSVC_PITCH_AT_LPC_HOP,
} rsvc_pitch_timing;

typedef struct {
#if !defined(RSVC_RATE) || RSVC_RATE == 600
    int64_t sample; /* Input sample at the window center, possibly negative at startup. */
#endif
    unsigned period_q8;
    int voicing;
} rsvc_pitch_estimate;

RSVC_PITCH_API void rsvc_pitch_init(rsvc_pitch_state *state);
RSVC_PITCH_API void rsvc_pitch_advance(rsvc_pitch_state *state, const int16_t speech[80]);
RSVC_PITCH_API rsvc_pitch_estimate rsvc_pitch_analyze(rsvc_pitch_state *state, rsvc_pitch_timing timing);
RSVC_PITCH_API unsigned rsvc_pitch_band_mask(const rsvc_pitch_state *state, unsigned period,
                                           bool low_band_only, unsigned previous_period);

#if !defined(RSVC_RATE) || RSVC_RATE == 600 || RSVC_RATE == 1200
RSVC_PITCH_API bool rsvc_pitch_voiced(const rsvc_pitch_state *state, rsvc_pitch_estimate estimate,
                                     unsigned previous_period);
#endif

enum { voicing_bands = 5 };

/* Frequency in Q32 turns per sample at 8 kHz. */
static inline unsigned voicing_band(uint32_t frequency)
{
 unsigned band=(frequency>=(1u<<29))+(frequency>=(1u<<30)); /* 1 and 2 kHz */
 band+=(frequency>=(1u<<28))+(frequency>=(3u<<29)); /* 500 Hz and 3 kHz */
 return band;
}
