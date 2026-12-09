/* SPDX-License-Identifier: LGPL-2.1-only */
/* RSVC modifications recorded on 2026-12-09 for the 600 bit/s integration. */
/* Spectral-grid analysis and synthesis from Codec2 by David Rowe and contributors. */
#include <math.h>
#include <assert.h>

#include "codec_core_700.h"
#include "pitch_tracker.h"
#include "spectral/phase.h"
#include "spectral/postfilter.h"
#include "spectral/sine.h"

bool rsvc_spectral_core_init(rsvc_spectral_core *state, rsvc_pitch_state *pitch_tracker)
{
    *state = (rsvc_spectral_core){0};
    state->c2const = rsvc_spectral_c2const_create(RSVC_SAMPLE_RATE, N_S);
    state->n_samp = state->c2const.n_samp;
    state->m_pitch = state->c2const.m_pitch;
    if (state->n_samp != rsvc700_hop_samples || state->m_pitch != rsvc700_pitch_samples)
        return false;

    if (pitch_tracker) {
        state->pitch_tracker = pitch_tracker;
        rsvc_pitch_init(pitch_tracker);
        state->fft_fwd_cfg = rsvc_float_fft_alloc(FFT_ENC, 0, NULL, NULL);
        if (!state->fft_fwd_cfg)
            goto failed;
        rsvc_spectral_make_analysis_window(&state->c2const, state->w);
        rsvc_spectral_mel_sample_freqs_kHz(state->level_freqs_kHz, NEWAMP1_K,
                                          rsvc_spectral_ftomel(200.0), rsvc_spectral_ftomel(3700.0));
        rsvc1200_npp_init(&state->npp_700c);
    } else {
        state->fftr_inv_cfg = rsvc_float_fftr_alloc(FFT_DEC, 1, NULL, NULL);
        state->phase_fft_fwd_cfg = rsvc_float_fft_alloc(NEWAMP1_PHASE_NFFT, 0, NULL, NULL);
        state->phase_fft_inv_cfg = rsvc_float_fft_alloc(NEWAMP1_PHASE_NFFT, 1, NULL, NULL);
        if (!state->fftr_inv_cfg || !state->phase_fft_fwd_cfg || !state->phase_fft_inv_cfg)
            goto failed;
        rsvc_spectral_make_synthesis_window(&state->c2const, state->Pn);
        state->phase_random = 1;
    }

    rsvc_spectral_grid_init(state->rate_K_sample_freqs_kHz);
    state->post_filter_en = 1;
    return true;

failed:
    rsvc_spectral_core_destroy(state);
    return false;
}

void rsvc_spectral_core_destroy(rsvc_spectral_core *state)
{
    if (state->fft_fwd_cfg)
        rsvc_float_fft_free(state->fft_fwd_cfg);
    if (state->fftr_inv_cfg)
        rsvc_float_fftr_free(state->fftr_inv_cfg);
    if (state->phase_fft_fwd_cfg)
        rsvc_float_fft_free(state->phase_fft_fwd_cfg);
    if (state->phase_fft_inv_cfg)
        rsvc_float_fft_free(state->phase_fft_inv_cfg);
}

void rsvc_analyze_spectral_10ms(rsvc_spectral_core *state, MODEL *model, const int16_t *pcm)
{
    const unsigned previous_period = state->pitch_tracker->previous_voiced_period;
    rsvc_pitch_advance(state->pitch_tracker, pcm);
    const rsvc_pitch_estimate estimate =
        rsvc_pitch_analyze(state->pitch_tracker, RSVC_PITCH_AT_ENVELOPE);
    assert(estimate.sample == state->pitch_tracker->pitch_samples_seen - state->m_pitch / 2);

    COMP spectrum[FFT_ENC];
    rsvc_spectral_dft_speech(&state->c2const, state->fft_fwd_cfg, spectrum,
                             state->pitch_tracker->speech, state->w);
    model->Wo = (TWO_PI * 256.0) / estimate.period_q8;
    model->L = (int)floorf(PI / model->Wo);
    if (model->Wo * model->L >= 0.95f * PI)
        --model->L;
    rsvc_spectral_estimate_amplitudes(model, spectrum);
    model->voiced = rsvc_pitch_voiced(state->pitch_tracker, estimate, previous_period);
}

static void limit_output(float *pcm, int samples)
{
    float peak = 0.0f;
    for (int i = 0; i < samples; ++i)
        if (pcm[i] > peak)
            peak = pcm[i];

    const float over = peak / 30000.0;
    if (over > 1.0) {
        const float gain = 1.0 / (over * over);
        for (int i = 0; i < samples; ++i)
            pcm[i] *= gain;
    }
}

void rsvc_synthesize_spectral_10ms(rsvc_spectral_core *state, int16_t *pcm,
                                  MODEL *model, COMP phase[], float gain)
{
    const int hop = state->n_samp;
    rsvc_spectral_phase_synth_zero_order(hop, model, &state->ex_phase, phase, &state->phase_random);
    rsvc_spectral_postfilter(model, &state->bg_est, &state->phase_random);
    rsvc_spectral_synthesise(hop, state->fftr_inv_cfg, state->Sn_, model, state->Pn, 1);
    for (int i = 0; i < hop; ++i)
        state->Sn_[i] *= gain;
    limit_output(state->Sn_, hop);
    for (int i = 0; i < hop; ++i) {
        const float sample = state->Sn_[i];
        pcm[i] = sample > 32767.0 ? 32767 : sample < -32767.0 ? -32767 : (int16_t)sample;
    }
}
