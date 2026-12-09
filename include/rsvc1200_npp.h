/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef RSVC1200_NPP_H
#define RSVC1200_NPP_H

#include "rsvc.h"

#if !defined(RSVC_RATE) || RSVC_RATE == 600 || RSVC_RATE == 1200
#ifdef __cplusplus
extern "C" {
#endif

enum {
    RSVC1200_NPP_SAMPLES = 160,
    RSVC1200_NPP_BANDS = 8,
    RSVC1200_NPP_HISTORY = 5,
};

typedef struct {
    int32_t filter_memory[RSVC1200_NPP_BANDS - 1][2];
    uint64_t power[RSVC1200_NPP_BANDS];
    uint64_t minimum[RSVC1200_NPP_BANDS];
    uint64_t history[RSVC1200_NPP_HISTORY][RSVC1200_NPP_BANDS];
    int32_t gain[RSVC1200_NPP_BANDS];
    unsigned frames, blocks, next_block;
} rsvc1200_npp;

/* Optional transmit preprocessing. Initialize once and call on each
 * consecutive 20 ms PCM block before passing it to the encoder. */
void rsvc1200_npp_init(rsvc1200_npp *state);
void rsvc1200_npp_process(rsvc1200_npp *state, int16_t pcm[RSVC1200_NPP_SAMPLES]);

#ifdef __cplusplus
}
#endif
#endif

#endif
