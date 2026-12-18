/* SPDX-License-Identifier: GPL-3.0-only */

#ifndef RSVC_1200_CODEC_KERNELS_H
#define RSVC_1200_CODEC_KERNELS_H

/* Select the 80 ms mode when compiling the shared fixed-point kernels. */
#define RSVC1200_KERNELS
#include "../pitch_tracker.c"
#include "../codec_core.c"
#include "../lpc_endpoint.h"

enum { frame_samples = RSVC3200_SAMPLES, pitch_span = (127u * 7340032u + 2u) / 5u };

enum { quiet_gain_limit = 7, quiet_gain_extra_step = 18200 };

static int32_t synthesis_gain_from_index(unsigned index, bool quiet_range)
{
    const int32_t gain = rsvc_gain_from_index(index);
    return quiet_range && index < quiet_gain_limit ?
        gain - (quiet_gain_limit - (int)index) * quiet_gain_extra_step : gain;
}

static unsigned quantize_quiet_gain(int32_t power)
{
    const int32_t minimum = synthesis_gain_from_index(0, true);
    const int32_t stride = synthesis_gain_from_index(1, true) - minimum;
    const int32_t nearest = (power - minimum + stride / 2) / stride;
    return nearest < 0 ? 0 : nearest > quiet_gain_limit ? quiet_gain_limit : (unsigned)nearest;
}

typedef struct {
    lpc_spectral_vector envelope;
    uint8_t weights[spectral_order];
    uint32_t pitch_wo;
    unsigned gain;
    int32_t gain_power;
    bool voiced;
} frame_analysis;

static frame_analysis analyze_frame(rsvc1200_encoder *state, const int16_t pcm[frame_samples])
{
    nlp_advance(state, pcm);
    nlp_advance(state, pcm + 80);
    const rsvc_pitch_estimate estimate = rsvc_pitch_analyze(&state->pitch, RSVC_PITCH_AT_LPC_HOP);
    const unsigned period = estimate.period_q8;
    const uint32_t pitch = (uint32_t)((UINT64_C(1) << 40) / period);
    frame_analysis frame = {
        .pitch_wo = pitch,
        .voiced = rsvc_pitch_voiced(&state->pitch, estimate, 0),
    };

    for (unsigned j = 21; j < 300; ++j)
        state->windowed[j] = ((int32_t)state->filtered_speech[j] * c2_window[j]) >> 15;
    uint32_t lsf[spectral_order];
    frame.gain = lpc_analyze(state->windowed, lsf, clean_lpc_bandwidth[frame.voiced], NULL, &frame.gain_power);
    for (unsigned j = 0; j < spectral_order; ++j)
        frame.envelope[j] = (int32_t)(((uint64_t)lsf[j] * 64000 + (UINT64_C(1) << 31)) >> 32);
    spectral_weights(state->pitch.power, frame.envelope, frame.weights);
    if (frame.voiced) {
        for (unsigned j = 0; j < spectral_order; ++j) {
            if (frame.envelope[j] < 8000 && frame.weights[j] < 2)
                ++frame.weights[j];
            if (frame.envelope[j] > 20000 && frame.weights[j] > 0)
                --frame.weights[j];
        }
    }
    return frame;
}

static inline uint32_t lsf_phase(unsigned lsf)
{
    /* 2^32 / 64000 = 2^23 / 125. Split 2^23 into 67108 * 125 + 108. */
    return lsf * 67108u + lsf * 108u / 125u;
}

static void synthesize_frame(rsvc1200_decoder *state, const lpc_spectral_vector envelope,
                             uint32_t pitch, uint32_t following_pitch, unsigned gain_index, bool quiet_range, bool voiced,
                             int16_t pcm[frame_samples])
{
    uint32_t lsp[spectral_order];
    for (unsigned j = 0; j < spectral_order; ++j)
        lsp[j] = lsf_phase((unsigned)envelope[j]);
    const int32_t gain = synthesis_gain_from_index(gain_index, quiet_range);
    /* Keep frequencies below 1 kHz periodic in voiced frames. The upper
     * bands use the existing noise synthesis on the harmonic grid. */
    const unsigned periodic_bands = 2;
    const unsigned mask = voiced ? (1u << periodic_bands) - 1 : 0;
    const unsigned harmonics = 0x80000000u / pitch;
    const bool continuous = voiced && state->voiced;
    /* Glide between nearby pitches. A large step needs a crossfade
     * between the old and new pitches to avoid sweeping through both. */
    const bool jump = continuous &&
                      (8u * pitch > 11u * state->wo || 8u * state->wo > 11u * pitch);
    const uint32_t start = continuous && !jump ? state->wo : pitch;
    int32_t amplitude[81];
    const int32_t noise_gain = amplitudes(state, lsp, pitch, (int)harmonics, gain,
                                          state->envelope_re, state->envelope_im, amplitude, 0);
    if (!voiced)
        amplitude[1] = mul(amplitude[1], first_noise_floor, 15);

    synthesize(state, pcm, start, pitch, (int)harmonics, mask, jump, false, amplitude,
               state->envelope_re, state->envelope_im, noise_gain);

    /* Move partway toward the next coded pitch on the second hop. */
    const bool can_glide = continuous && !jump;
    const int64_t pitch_change = (int64_t)following_pitch - pitch;
    const int64_t pitch_limit = pitch / 8;
    uint32_t finish = pitch;
    if (can_glide && gain_index > 10 && following_pitch && pitch_change >= -pitch_limit && pitch_change <= pitch_limit)
        finish = (uint32_t)((int64_t)pitch + pitch_change * 37 / 128);

    const unsigned second_harmonics = finish == pitch ? harmonics : 0x80000000u / finish;
    if (finish != pitch) {
        amplitudes(state, lsp, finish, (int)second_harmonics, gain, state->envelope_re, state->envelope_im,
                   amplitude, 0);
    }
    synthesize(state, pcm + 80, pitch, finish, (int)second_harmonics, mask, false, false, amplitude,
               state->envelope_re, state->envelope_im, noise_gain);
    state->wo = finish;
    state->voiced = voiced;
}


#endif
