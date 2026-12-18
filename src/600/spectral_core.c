/* SPDX-License-Identifier: LGPL-2.1-only */
/* RSVC modifications recorded on 2026-12-09 for the 600 bit/s integration. */
/* 2026-12-17: advance the phase generator by a fixed stride per hop. */
/* 2026-12-18: use equal-power overlap between unvoiced hops. */
/* Spectral-grid analysis and synthesis from Codec2 by David Rowe and contributors. */
#include <math.h>
#include <assert.h>

#include "spectral_core.h"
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
    if (state->n_samp != spectral_hop_samples || state->m_pitch != spectral_pitch_samples)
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
        rsvc1200_npp_init(&state->noise_preprocessor);
    } else {
        state->fftr_inv_cfg = rsvc_float_fftr_alloc(FFT_DEC, 1, NULL, NULL);
        state->phase_fft_fwd_cfg = rsvc_float_fft_alloc(NEWAMP1_PHASE_NFFT, 0, NULL, NULL);
        state->phase_fft_inv_cfg = rsvc_float_fft_alloc(NEWAMP1_PHASE_NFFT, 1, NULL, NULL);
        if (!state->fftr_inv_cfg || !state->phase_fft_fwd_cfg || !state->phase_fft_inv_cfg)
            goto failed;
        rsvc_spectral_make_synthesis_window(&state->c2const, state->Pn);
        /* The two halves of the trapezoid weight independent noise windows. */
        for (int i = 0; i < state->n_samp; ++i) {
            const float rise = state->Pn[i], fall = state->Pn[i + state->n_samp];
            state->noise_overlap_gain[i] = 1.0f / sqrtf(rise * rise + fall * fall);
        }
        state->phase_random = 1;
        state->periodic_limit = TWO_PI;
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
                                  MODEL *model, COMP phase[], float gain, float amplitude_scale)
{
    const int hop = state->n_samp;
    /* Reserve a separate range of the phase generator for every 10 ms.
     * Synthesis and postfiltering each consume at most MAX_AMP draws.
     * The affine jump is 321 steps of rsvc_random15 modulo 2^32.
     * An odd stride preserves the period of the generator. */
    _Static_assert(2 * MAX_AMP < 321, "Increase the phase generator stride");
    uint32_t hop_random = state->phase_random;
    state->phase_random = hop_random * UINT32_C(2197673837) + UINT32_C(2329343225);
    rsvc_spectral_phase_synth_zero_order(hop, model, &state->ex_phase, phase, &hop_random,
                                         state->periodic_limit);
    rsvc_spectral_postfilter(model, &state->bg_est, &hop_random);
    if (amplitude_scale != 1.0f)
        for (int h = 1; h <= model->L; ++h)
            model->A[h] *= amplitude_scale;
    rsvc_spectral_synthesise(hop, state->fftr_inv_cfg, state->Sn_, model, state->Pn, 1);
    if (!model->voiced && state->previous_unvoiced)
        for (int i = 0; i < hop; ++i)
            state->Sn_[i] *= state->noise_overlap_gain[i];
    state->previous_unvoiced = !model->voiced;
    for (int i = 0; i < hop; ++i)
        state->Sn_[i] *= gain;
    limit_output(state->Sn_, hop);
    float squared_derivative = 0.0f, energy = 0.0f;
    if (state->limit_negative_peaks) {
        for (int i = 1; i < hop; ++i) {
            const float delta = state->Sn_[i] - state->Sn_[i - 1];
            squared_derivative += delta * delta;
            energy += state->Sn_[i] * state->Sn_[i];
        }
        energy /= hop - 1;
    }
    /* A low-level isolated peak can be sharper than either adjacent sample. */
    const bool suppress = state->limit_negative_peaks && (!model->voiced || energy < 1050.0f * 1050.0f);
    for (int i = 0; i < hop; ++i) {
        float sample = state->Sn_[i];
        if (suppress && i > 0 && i + 1 < hop) {
            const float before = state->Sn_[i - 1], after = state->Sn_[i + 1];
            const float rise = sample - before, fall = sample - after;
            const float rebound = fminf(fabsf(rise), fabsf(fall));
            if (rise * fall > 0 && rebound > 165.0f && 1.5f * fabsf(after - before) <= rebound) {
                const float remaining = (squared_derivative - rise * rise - fall * fall) / (hop - 3);
                const float strength = 4.70f * sqrtf(fmaxf(remaining, 256.0f));
                if (rebound > strength)
                    sample -= copysignf(0.75f * (rebound - strength), rise);
            }
        }
        if (state->limit_negative_peaks && sample < -29500.0f) {
            const float excess = -sample - 29500.0f;
            sample = -29500.0f - 3260.0f * excess / (excess + 3260.0f);
        }
        pcm[i] = sample > 32767.0 ? 32767 : sample < -32767.0 ? -32767 : (int16_t)sample;
    }
}
