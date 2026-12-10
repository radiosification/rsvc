/* SPDX-License-Identifier: GPL-3.0-only */
#ifndef ANALYSIS_SHAPES_H
#define ANALYSIS_SHAPES_H

#include <math.h>

static inline void fft_unvoiced_envelope(const COMP fft[], const float frequency[],
                                         int count, int sample_rate, float shape[])
{
    const float bin_khz = sample_rate / (1000.0f * FFT_ENC);
    float peak = 0.0f;
    for (int k = 0; k < count; k++) {
        const float left = k ? frequency[k-1] : 2.0f * frequency[0] - frequency[1];
        const float right = k + 1 < count ? frequency[k+1] : sample_rate / 2000.0f;
        const float center = frequency[k];
        int begin = (int)ceilf(left / bin_khz);
        int end = (int)floorf(right / bin_khz);
        float energy = 0.0f, weights = 0.0f;
        for (int bin = begin; bin <= end; bin++) {
            float position = bin * bin_khz;
            float weight = position < center ? (position - left) / (center - left)
                                             : (right - position) / (right - center);
            energy += weight * (fft[bin].real*fft[bin].real + fft[bin].imag*fft[bin].imag);
            weights += weight;
        }
        shape[k] = energy / weights;
        peak = fmaxf(peak, shape[k]);
    }
    float floor = fmaxf(1e-16f, 1e-5f * peak);
    for (int k = 0; k < count; k++)
        shape[k] = 10.0f * log10f(fmaxf(floor, shape[k]));
}

static inline void linear_voiced_envelope(const MODEL *model, const float frequency[],
                                          int count, int sample_rate, float shape[])
{
    float harmonics[MAX_AMP + 1], peak = -100.0f;
    const float f0_khz = model->Wo * (sample_rate / (1000.0f * TWO_PI));
    for (int h = 1; h <= model->L; h++) {
        harmonics[h] = 20.0f * log10f(model->A[h] + 1e-16f);
        peak = fmaxf(peak, harmonics[h]);
    }
    for (int h = 1; h <= model->L; h++)
        harmonics[h] = fmaxf(peak - 50.0f, harmonics[h]);
    for (int k = 0; k < count; k++) {
        float position = fminf(model->L, fmaxf(1.0f, frequency[k] / f0_khz));
        int lower = (int)position;
        int upper = lower < model->L ? lower + 1 : lower;
        shape[k] = harmonics[lower] + (position - lower) * (harmonics[upper] - harmonics[lower]);
    }
}

#endif
