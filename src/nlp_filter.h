/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include <limits.h>

#include "wide_math.h"

/* The decimator's 48 nonzero Q30 coefficients are symmetric. Reuse each
 * coefficient for a pair while preserving the rounding of each product. */
static inline int32_t rsvc_pitch_decimator(const int32_t *newest)
{
    static const int32_t coefficients[24] = {
    -1161587, -1182012, -996098, -454079, 590925, 2150689,
    3979127, 5524339, 6004865, 4621036, 862048, -5175931,
    -12569018, -19541323, -23692416, -22463334, -13753378, 3457961,
    28651524, 59614816, 92670302, 123267623, 146825669, 159639167,
    };
    int32_t recent = 0, older = 0;
    /* Each half has an absolute coefficient sum below one in Q30. */
    for (int tap = 0; tap < 24; tap++) {
        const int32_t coefficient = coefficients[tap];
        recent += (int32_t)m17_smul_shift(newest[-tap], coefficient, 30);
        older += (int32_t)m17_smul_shift(newest[tap - 47], coefficient, 30);
    }

    const int64_t result = (int64_t)recent + older;
    return result > INT32_MAX ? INT32_MAX : result < INT32_MIN ? INT32_MIN : (int32_t)result;
}
