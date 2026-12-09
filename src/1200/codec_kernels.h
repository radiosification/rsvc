/* SPDX-License-Identifier: GPL-3.0-or-later */

#ifndef RSVC_1200_CODEC_KERNELS_H
#define RSVC_1200_CODEC_KERNELS_H

/* Select the 80 ms mode when compiling the shared fixed-point kernels. */
#define RSVC1200_KERNELS
#include "../pitch_tracker.c"
#include "../codec_core.c"
#include "../lpc_endpoint.h"

enum { frame_samples = RSVC3200_SAMPLES, pitch_span = (127u * 7340032u + 2u) / 5u };

typedef struct {
    lpc_spectral_vector envelope;
    uint8_t weights[spectral_order];
    uint32_t pitch_wo;
    unsigned gain;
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
    frame.gain = lpc_analyze(state->windowed, lsf, clean_lpc_bandwidth[frame.voiced], NULL);
    for (unsigned j = 0; j < spectral_order; ++j)
        frame.envelope[j] = (int32_t)(((uint64_t)lsf[j] * 64000 + (UINT64_C(1) << 31)) >> 32);
    spectral_weights(state->pitch.power, frame.envelope, frame.weights);
    return frame;
}

static void synthesize_frame(rsvc1200_decoder *state, const lpc_spectral_vector envelope,
                             uint32_t pitch, unsigned gain_index, bool voiced,
                             int16_t pcm[frame_samples], bool smooth_pitch)
{
    uint32_t lsp[spectral_order];
    for (unsigned j = 0; j < spectral_order; ++j)
        lsp[j] = (uint32_t)(((uint64_t)envelope[j] << 32) / 64000);
    const int32_t gain = rsvc_gain_from_index(gain_index);
    /* Keep the three bands below 2 kHz periodic in voiced frames. The
     * upper two use the existing noise synthesis on the harmonic grid. */
    const unsigned periodic_bands = 3;
    const unsigned mask = voiced ? (1u << periodic_bands) - 1 : 0;
    const unsigned harmonics = 0x80000000u / pitch;
    const bool continuous = voiced && state->voiced;
    const bool jump = !smooth_pitch && continuous &&
                      (8u * pitch > 11u * state->wo || 8u * state->wo > 11u * pitch);
    const uint32_t start = smooth_pitch && continuous ? state->wo : pitch;
    int32_t amplitude[81];
    amplitudes(state, lsp, pitch, (int)harmonics, gain, state->envelope_re, state->envelope_im,
               amplitude, NULL, 0);
    if (!voiced)
        amplitude[1] = mul(amplitude[1], 1049, 15);

    /* Glide to the coded pitch over the first 80 samples and hold it
     * for the second hop. Both hops share the destination spectrum. */
    synthesize(state, pcm, start, pitch, (int)harmonics, mask, jump, false, amplitude,
               state->envelope_re, state->envelope_im, NULL);
    synthesize(state, pcm + 80, pitch, pitch, (int)harmonics, mask, false, false, amplitude,
               state->envelope_re, state->envelope_im, NULL);
    state->wo = pitch;
    state->voiced = voiced;
}


#endif
