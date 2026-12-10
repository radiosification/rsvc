/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef CODEC2_SHORT_UV_SHAPE_H
#define CODEC2_SHORT_UV_SHAPE_H

#include "../spectral/sine.h"
#include "analysis_shapes.h"

static inline void analyse_short_unvoiced(C2CONST *constants, rsvc_float_fft_cfg fft,
                                           const int16_t speech[], const float frequencies[],
                                           int samples, float shape[NEWAMP1_GRID29_K])
{
    C2CONST shorter = *constants;
    shorter.nw = samples;
    float window[shorter.m_pitch];
    const int start = shorter.m_pitch / 2 - samples / 2;
    const float step = cosf(TWO_PI / (samples - 1));
    float previous = step, current = 1.0f;
    for (int i = 0; i < samples; i++) {
        window[start+i] = 0.5f - 0.5f * current;
        const float next = 2.0f * step * current - previous;
        previous = current;
        current = next;
    }

    COMP spectrum[FFT_ENC];
    rsvc_spectral_dft_speech(&shorter, fft, spectrum, speech, window);
    fft_unvoiced_envelope(spectrum, frequencies, NEWAMP1_GRID29_K, shorter.Fs, shape);
}

/* Match the original analysis centre and level while shortening the spectrum window. */
static inline void blend_short_unvoiced(C2CONST *constants, rsvc_float_fft_cfg fft,
                                        const int16_t speech[], const float frequencies[],
                                        int samples, float shape[NEWAMP1_GRID29_K])
{
    float short_shape[NEWAMP1_GRID29_K], difference = 0.0f;
    analyse_short_unvoiced(constants, fft, speech, frequencies, samples, short_shape);
    for (int i = 0; i < NEWAMP1_GRID29_K; i++)
        difference += shape[i] - short_shape[i];
    difference /= NEWAMP1_GRID29_K;
    for (int i = 0; i < NEWAMP1_GRID29_K; i++)
        shape[i] = 0.3f * shape[i] + 0.7f * (short_shape[i] + difference);
}

#endif
