/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

#include <stdint.h>

enum { lpc_endpoint_order = 12 };
typedef int32_t lpc_spectral_vector[lpc_endpoint_order];

static const int16_t lpc_endpoint_mean[lpc_endpoint_order] = {
 1741, 3163, 5030, 7534, 10992, 13149, 15805, 18275, 21006, 23273, 26169, 28129
};

static void lpc12_bound(lpc_spectral_vector vector)
{
 int32_t previous = 0;
 for (unsigned i = 0; i < lpc_endpoint_order; i++) {
  const int32_t maximum = 4000 * 8 - (lpc_endpoint_order - i) * 25 * 8;
  if (vector[i] < previous + 25 * 8) vector[i] = previous + 25 * 8;
  if (vector[i] > maximum) vector[i] = maximum;
  previous = vector[i];
 }
}

static inline unsigned lpc12_weighted_term(int32_t difference, unsigned weight)
{
 /* The seed, signed 16-bit first entry and four packed corrections
  * bound the difference between the target and a trial entry to 72960.
  * Divide by eight before squaring so 12 terms weighted by at most four
  * still fit in uint32_t. */
#ifdef RSVC1200_KERNELS
 /* Truncate negative differences toward zero without a branch. */
 const int32_t delta = (difference + ((difference >> 31) & 7)) >> 3;
#else
 const int32_t delta = difference / 8;
#endif
 return (unsigned)(delta * delta) << weight;
}

static unsigned lpc12_weighted_error(const int32_t *target, const int32_t *candidate,
                                      const uint8_t *weights)
{
 unsigned error = 0;
 for (unsigned i = 0; i < lpc_endpoint_order; i++)
  error += lpc12_weighted_term(target[i] - candidate[i], weights[i]);
 return error;
}
