/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "quantise.h"
#include <limits.h>
#include <string.h>

typedef int16_t lpc12_codebook[lpc_endpoint_order];
#define LPC12_ABSOLUTE lpc_endpoint_absolute
#define LPC12_RESIDUAL lpc_endpoint_residual
#define lpc12_read_row(book, index, row) ((void)(row), (book)[index])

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

static void lpc12_seed(lpc_spectral_vector vector, const lpc_spectral_vector previous, bool predictive)
{
 for (unsigned i = 0; i < lpc_endpoint_order; i++)
  vector[i] = predictive ? (4 * previous[i] + lpc_endpoint_mean[i] + 2) / 5 : 0;
}

static unsigned lpc12_error(const int32_t *target, const int32_t *candidate)
{
 unsigned error = 0;
 for (unsigned i = 0; i < lpc_endpoint_order; i++) {
  /* Q2 distance leaves ample room for a full 32-bit sum of squares. */
  const int32_t delta = (target[i] - candidate[i]) / 2;
  error += (unsigned)(delta * delta);
 }
 return error;
}

static inline unsigned lpc12_weighted_term(int32_t difference, unsigned weight)
{
 /* The seed, signed 16-bit first entry and four packed corrections
  * bound the difference between the target and a trial entry to 72960.
  * Divide by eight before squaring so 12 terms weighted by at most four
  * still fit in uint32_t. */
 const int32_t delta = difference / 8;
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

static unsigned lpc12_search_weighted(const int32_t *target,
                                     const int16_t (*row)[lpc_endpoint_order],
                                     unsigned entries, const uint8_t *weights)
{
 unsigned best = 0, limit = UINT_MAX;
 for (unsigned k = 0; k < entries; k++, row++) {
  unsigned error = 0;
  for (unsigned i = 0; i < lpc_endpoint_order && error < limit; i++)
   error += lpc12_weighted_term(target[i] - (*row)[i], weights[i]);
  if (error < limit) {
   limit = error;
   best = k;
  }
 }
 return best;
}

static inline unsigned lpc12_partial_error(const int32_t *target, const int16_t *row,
                                            unsigned from, unsigned to)
{
 unsigned error = 0;
 for (unsigned i = from; i < to; i++) {
  const int32_t delta = (target[i] - row[i]) / 2;
  error += (unsigned)(delta * delta);
 }
 return error;
}

static unsigned lpc12_search_unpacked(const int32_t *target,
                                     const int16_t (*row)[lpc_endpoint_order], unsigned entries)
{
 unsigned best_error = UINT_MAX, best = 0;
 for (unsigned k = 0; k < entries; k++, row++) {
  unsigned error = lpc12_partial_error(target, *row, 0, 2);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 2, 4);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 4, 8);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 8, lpc_endpoint_order);
  if (error < best_error) {
   best_error = error;
   best = k;
  }
 }
 return best;
}




static void lpc12_search(const lpc_spectral_vector target, const lpc12_codebook *book,
                         lpc_spectral_vector reconstructed, unsigned *indices, unsigned stages,
                         unsigned uniform_width, const uint8_t *weights,bool predictive)
{
 lpc_spectral_vector residual;
 for (unsigned i = 0; i < lpc_endpoint_order; i++)
  residual[i] = target[i] - reconstructed[i];

 unsigned offset = 0;
 for (unsigned stage = 0; stage < stages; stage++) {
  const unsigned entries = 1u << (uniform_width ? uniform_width : lpc12_endpoint_stage_bits(stage,predictive));
  unsigned best;
  if (weights && stage >= 2)
   best = lpc12_search_weighted(residual, book + offset, entries, weights);
  else
   best = lpc12_search_unpacked(residual, book + offset, entries);
  int16_t scratch[lpc_endpoint_order];
  const int16_t *row = lpc12_read_row(book, offset + best, scratch);
  for (unsigned i = 0; i < lpc_endpoint_order; i++) {
   residual[i] -= row[i];
   reconstructed[i] += row[i];
  }
  indices[stage] = best;
  offset += entries;
 }
 lpc12_bound(reconstructed);
}


static bool lpc12_encode_endpoint(uint8_t *bits, unsigned *at, lpc_spectral_vector previous,
                                 const lpc_spectral_vector target, bool allow_prediction,
                                 const uint8_t *weights)
{
 lpc_spectral_vector absolute, predicted;
 unsigned absolute_indices[lpc12_stages], predicted_indices[lpc12_stages];
 lpc12_seed(absolute, previous, false);
 lpc12_search(target, LPC12_ABSOLUTE, absolute, absolute_indices,lpc12_stages,0,weights,false);
 bool predictive = false;
 if (allow_prediction) {
  lpc12_seed(predicted, previous, true);
  lpc12_search(target, LPC12_RESIDUAL, predicted, predicted_indices,lpc12_stages,0,weights,true);
  if (weights)
   predictive = (uint64_t)lpc12_predictive_weight*lpc12_weighted_error(target, predicted, weights) <
                (uint64_t)lpc12_absolute_weight*lpc12_weighted_error(target, absolute, weights);
  else
   predictive = lpc12_error(target, predicted) < lpc12_error(target, absolute);
 }
 const unsigned *indices = predictive ? predicted_indices : absolute_indices;
 for (unsigned stage = 0; stage < lpc12_stages; stage++)
  rsvc_pack(bits, at, (int)indices[stage], lpc12_endpoint_stage_bits(stage,predictive));
 memcpy(previous, predictive ? predicted : absolute, sizeof(lpc_spectral_vector));
 return predictive;
}

static void lpc12_decode_endpoint(const uint8_t *bits, unsigned *at, lpc_spectral_vector previous)
{
 unsigned mode_bit = lpc12_prediction_bit;
 const bool predictive = rsvc_unpack(bits, &mode_bit, 1) != 0;
 const lpc12_codebook *book = predictive ? LPC12_RESIDUAL : LPC12_ABSOLUTE;
 lpc12_seed(previous, previous, predictive);
 unsigned offset = 0;
 for (unsigned stage = 0; stage < lpc12_stages; stage++) {
  const unsigned width = lpc12_endpoint_stage_bits(stage,predictive);
  const unsigned index = (unsigned)rsvc_unpack(bits, at, width);
  int16_t row[lpc_endpoint_order];
  const int16_t *coefficients = lpc12_read_row(book, offset + index, row);
  for (unsigned i = 0; i < lpc_endpoint_order; i++) previous[i] += coefficients[i];
  offset += 1u << width;
 }
 lpc12_bound(previous);
}
