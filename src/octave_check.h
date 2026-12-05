/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef DM32_OCTAVE_CHECK_H
#define DM32_OCTAVE_CHECK_H

/* Included by the analysis kernels after the pitch tables and integer square root. */
enum { octave_comparison_radius = 64, octave_score_one = 1024 };

typedef struct {
    int32_t x, y, xx, yy;
} octave_window_sums;

static int octave_normalized_score(octave_window_sums sums, int32_t sum_xy)
{
    const uint32_t x_energy = (uint32_t)(sums.xx - sums.x * sums.x / octave_comparison_radius);
    const uint32_t y_energy = (uint32_t)(sums.yy - sums.y * sums.y / octave_comparison_radius);
    if (!x_energy || !y_energy)
        return 0;

    /* Scale both energies together so the product fits the native square root. */
    const int exponent = 16 - __builtin_clz(x_energy | y_energy);
    const unsigned shift = exponent > 0 ? (unsigned)exponent : 0;
    const uint32_t norm = root((x_energy >> shift) * (y_energy >> shift));
    if (!norm)
        return 0;
    const int32_t cross = sum_xy - sums.x * sums.y / octave_comparison_radius;
    return ((cross >> shift) * octave_score_one) / (int32_t)norm;
}

static int octave_full_score(const int32_t *x, const int32_t *y, octave_window_sums *sums)
{
    octave_window_sums values = {0};
    int32_t cross = 0;
    for (unsigned i = 0; i < 2 * octave_comparison_radius; i += 2) {
        const int32_t a = x[i], b = y[i];
        values.x += a;
        values.y += b;
        values.xx += a * a;
        values.yy += b * b;
        cross += a * b;
    }
    *sums = values;
    return octave_normalized_score(values, cross);
}

static inline int octave_period_correlation(const int32_t filtered[320], unsigned lag)
{
    const unsigned begin = 160 - octave_comparison_radius - lag / 2;
    octave_window_sums sums;
    return octave_full_score(filtered + begin, filtered + begin + lag, &sums);
}

static int octave_best_range(const int32_t filtered[320], unsigned first, unsigned last, unsigned *lag)
{
    enum { window_span = 2 * octave_comparison_radius, lag_stride = 4 };
    octave_window_sums windows[lag_stride];
    int best = INT_MIN;
    for (unsigned candidate = first; candidate <= last; ++candidate) {
        const unsigned offset = candidate - first;
        const unsigned begin = 160 - octave_comparison_radius - candidate / 2;
        const int32_t *x = filtered + begin, *y = x + candidate;
        octave_window_sums *sums = &windows[offset % lag_stride];
        int score;
        if (offset < lag_stride) {
            score = octave_full_score(x, y, sums);
        } else {
            /* Four lags later, each decimated window moves one sample in
             * the opposite direction. Only the dot product needs a rescan. */
            const int32_t x_in = x[0], x_out = x[window_span];
            const int32_t y_in = y[window_span - 2], y_out = y[-2];
            sums->x += x_in - x_out;
            sums->y += y_in - y_out;
            sums->xx += x_in * x_in - x_out * x_out;
            sums->yy += y_in * y_in - y_out * y_out;
            int32_t cross = 0;
            for (unsigned i = 0; i < window_span; i += 2)
                cross += x[i] * y[i];
            score = octave_normalized_score(*sums, cross);
        }
        if (score > best) {
            best = score;
            *lag = candidate;
        }
    }
    return best;
}

static int octave_best_period(const int32_t filtered[320], unsigned period, unsigned *lag)
{
    return octave_best_range(filtered, period * 9 / (10 * 256),
                             (period * 11 + 10 * 256 - 1) / (10 * 256), lag);
}

static void octave_filter_speech(const int16_t speech[320], int32_t filtered[320])
{
    for (unsigned i = 1; i < 319; ++i) {
        /* A 64-point comparison with 10-bit samples bounds the sums and
           the mean-removal products, without wide arithmetic in the loop. */
        const int32_t sum = (int32_t)speech[i - 1] + 2 * (int32_t)speech[i] + speech[i + 1];
        filtered[i] = sum >> 8;
    }
}

static unsigned octave_lower_period(const int16_t speech[320], unsigned initial,
                                    int32_t filtered[320])
{
    octave_filter_speech(speech, filtered);
    unsigned lag = 0;
    const int short_fit = octave_best_period(filtered, initial, &lag);
    const int long_fit = octave_best_period(filtered, initial * 2, &lag);
    /* Same evidence thresholds as the host trial, rounded on the Q10 scale. */
    if (long_fit < 799 || long_fit - short_fit < 195)
        return 0;
    return lag * 256;
}

/* Start recovery from a recent pitch of at least 100 Hz. The lag limit
 * keeps comparisons at the short window's center inside the history. */
enum { octave_recovery_max_period = 80 * 256, octave_centered_max_lag = 110 };

static inline bool octave_can_recover(unsigned prior)
{
    return prior && prior <= octave_recovery_max_period;
}

static inline const int32_t *octave_centered_samples(const int32_t *filtered)
{
    return filtered + (lpc12_pitch_window_center - 160);
}

/* Strong repetition at both lags can be a subharmonic rather than a
 * real pitch drop. Keep a trusted short period when the long one is an
 * approximate whole multiple and has little repetition advantage. */
static inline bool octave_tracks_subharmonic(unsigned prior, unsigned period, unsigned shorter,
                                             int short_score, int long_score)
{
    enum { minimum_score_q10 = 900, maximum_deficit_q10 = 64 };
    if (prior > 56 * 256 || period * 4 < prior * 7 ||
        short_score < minimum_score_q10 || short_score + maximum_deficit_q10 < long_score)
        return false;
    const unsigned multiple = (period + shorter / 2) / shorter;
    if (multiple < 2 || multiple > 8)
        return false;
    const unsigned expected = multiple * shorter;
    const unsigned difference = expected > period ? expected - period : period - expected;
    return difference <= shorter / 3;
}

/* Recheck the recent period when the spectral candidate loses voicing or
 * moves far enough to be a harmonic or subharmonic of the recent pitch. */
static unsigned octave_recover_pitch_with_ties(const int32_t *filtered, unsigned prior,
                                               unsigned period, bool voiced, bool keep_subharmonic_ties)
{
    enum { min_repetition_q10 = 780, min_advantage_q10 = 123 };
    if (voiced && period * 3 <= prior * 4 && prior * 3 <= period * 4)
        return 0;

    const int32_t *centered = octave_centered_samples(filtered);
    const unsigned center = (prior + 128) / 256;
    const unsigned radius = (center + 7) / 8;
    const unsigned first = center > 20 + radius ? center - radius : 20;
    const unsigned last = center + radius;
    unsigned lag = 0;
    const int score = octave_best_range(centered, first, last, &lag);
    if (score < min_repetition_q10)
        return 0;
    if (voiced) {
        const unsigned current = (period + 128) / 256;
        const int32_t *samples = current <= octave_centered_max_lag ? centered : filtered;
        const int current_score = octave_period_correlation(samples, current);
        if (score < current_score + min_advantage_q10 &&
            !(keep_subharmonic_ties &&
              octave_tracks_subharmonic(prior, period, lag * 256, score, current_score)))
            return 0;
    }

    /* Interpolate the peak so short periods keep their fractional lag. */
    int fraction = 0;
    if (lag > first && lag < last) {
        const int left = octave_period_correlation(centered, lag - 1);
        const int right = octave_period_correlation(centered, lag + 1);
        const int curvature = 2 * score - left - right;
        if (curvature > 0)
            fraction = (right - left) * 128 / curvature;
    }
    return (unsigned)((int)(lag * 256) + fraction);
}

static inline unsigned octave_recover_pitch(const int32_t *filtered, unsigned prior,
                                            unsigned period, bool voiced)
{
    return octave_recover_pitch_with_ties(filtered, prior, period, voiced, false);
}

/* Allow up to 50% spectral residual in the bottom band when the
 * waveform repeats strongly at the selected pitch. */
static inline bool octave_low_band_voiced(const int32_t *filtered, unsigned period,
                                          uint64_t signal, uint64_t error)
{
    enum { strong_repetition_q10 = 850 };
    return period <= octave_recovery_max_period && signal > error * 2 &&
           octave_period_correlation(octave_centered_samples(filtered), (period + 128) / 256) >=
               strong_repetition_q10;
}

#endif
