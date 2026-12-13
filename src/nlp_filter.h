/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

#include <limits.h>

#include "wide_math.h"

/* First half of the symmetric 48-tap, 600 Hz NLP low-pass filter. */
#define RSVC_PITCH_FIR(X) \
    X(-1.0818124e-03) X(-1.1008344e-03) X(-9.2768838e-04) X(-4.2289438e-04) \
    X(5.5034190e-04) X(2.0029849e-03) X(3.7058509e-03) X(5.1449415e-03) \
    X(5.5924666e-03) X(4.3036754e-03) X(8.0284511e-04) X(-4.8204610e-03) \
    X(-1.1705810e-02) X(-1.8199275e-02) X(-2.2065282e-02) X(-2.0920610e-02) \
    X(-1.2808831e-02) X(3.2204775e-03) X(2.6683811e-02) X(5.5520624e-02) \
    X(8.6305944e-02) X(1.1480192e-01) X(1.3674206e-01) X(1.4867556e-01)

enum { rsvc_pitch_fir_taps = 48 };

/* The decimator's 48 nonzero Q30 coefficients are symmetric. Reuse each
 * coefficient for a pair while preserving the rounding of each product. */
static inline int32_t rsvc_pitch_decimator(const int32_t *newest)
{
#define RSVC_PITCH_Q30(value) ((int32_t)((value) * 1073741824.0 + ((value) < 0 ? -0.5 : 0.5))),
    static const int32_t coefficients[] = { RSVC_PITCH_FIR(RSVC_PITCH_Q30) };
#undef RSVC_PITCH_Q30
    int32_t accumulated = 0;
    for (int tap = 0; tap < rsvc_pitch_fir_taps / 2; tap++) {
        const int32_t coefficient = coefficients[tap];
        const int32_t recent = newest[-tap], older = newest[tap + 1 - rsvc_pitch_fir_taps];
        int32_t combined;
        if (__builtin_add_overflow(recent, older, &combined)) {
            accumulated += (int32_t)m17_smul_shift(recent, coefficient, 30)
                         + (int32_t)m17_smul_shift(older, coefficient, 30);
            continue;
        }

        /* The sum of two floors is the floor of the combined product,
         * less the carry out of the two Q30 remainders. */
        const uint32_t recent_low = ((uint32_t)recent * (uint32_t)coefficient) & ((1u << 30) - 1u);
        const uint32_t older_low = ((uint32_t)older * (uint32_t)coefficient) & ((1u << 30) - 1u);
        const int32_t carry = (int32_t)((recent_low + older_low) >> 30);
        accumulated += (int32_t)m17_smul_shift(combined, coefficient, 30) - carry;
    }
    /* The input is bounded by the square of a 16-bit PCM sample plus one.
     * The full filter's absolute coefficient sum is below 1.8. */
    return accumulated;
}

#undef RSVC_PITCH_FIR
