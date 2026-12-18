/* SPDX-License-Identifier: LGPL-2.1-only */
/* RSVC modifications recorded on 2026-12-09 for the 600 bit/s integration. */
/* 2026-12-18: track equal-power overlap between unvoiced hops. */
/* RSVC spectral-grid state, derived from Codec2 by David Rowe and contributors. */
#pragma once

#include "spectral/defines.h"
#include "spectral/envelope.h"
#include "rsvc1200_npp.h"

enum { spectral_hop_samples = RSVC_SAMPLE_RATE / 100, spectral_pitch_samples = 4 * spectral_hop_samples };

typedef struct {
    C2CONST c2const;
    int n_samp, m_pitch;
    rsvc_float_fft_cfg fft_fwd_cfg;
    float w[spectral_pitch_samples];
    rsvc_pitch_state *pitch_tracker;
    rsvc1200_npp noise_preprocessor;

    rsvc_float_fftr_cfg fftr_inv_cfg;
    float Pn[2 * spectral_hop_samples], Sn_[2 * spectral_hop_samples];
    float ex_phase, bg_est, periodic_limit;
    float noise_overlap_gain[spectral_hop_samples];
    bool limit_negative_peaks, previous_unvoiced;
    uint32_t phase_random;

    float rate_K_sample_freqs_kHz[NEWAMP1_GRID29_K], level_freqs_kHz[NEWAMP1_K];
    float previous_gain, prev_rate_K_vec_[NEWAMP1_GRID29_K], Wo_left;
    int voicing_left, post_filter_en;
    rsvc_float_fft_cfg phase_fft_fwd_cfg, phase_fft_inv_cfg;
} rsvc_spectral_core;

bool rsvc_spectral_core_init(rsvc_spectral_core *state, rsvc_pitch_state *pitch_tracker);
void rsvc_spectral_core_destroy(rsvc_spectral_core *state);
void rsvc_analyze_spectral_10ms(rsvc_spectral_core *state, MODEL *model, const int16_t *pcm);
void rsvc_synthesize_spectral_10ms(rsvc_spectral_core *state, int16_t *pcm,
                                  MODEL *model, COMP phase[], float gain, float amplitude_scale);
