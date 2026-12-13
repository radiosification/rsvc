/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

#include "quantise.h"
#include "lpc_spectrum.h"
#include <limits.h>
#include <string.h>

#ifdef DM32_LPC12_PACKED
/* Stage zero needs the original width. Later stages fit in signed 12 bits. */
enum { lpc12_first_rows = 256, lpc12_packed_row_bytes = lpc_endpoint_order * 3 / 2 };
typedef struct {
 const int16_t (*first)[lpc_endpoint_order];
 const uint8_t *packed;
} lpc12_codebook;
#include "3200/lpc12_packed_books.h"
#define LPC12_ABSOLUTE (&lpc12_absolute)
#define LPC12_RESIDUAL (&lpc12_residual)

static inline void lpc12_expand_pair(const uint8_t *in, int32_t *a, int32_t *b)
{
 *a = ((in[0] | (in[1] & 15) << 8) ^ 2048) - 2048;
 *b = (((in[1] >> 4) | in[2] << 4) ^ 2048) - 2048;
}

/* Each packed row is 18 bytes. Read the aligned halfword for each pair. */
static inline void lpc12_read_pair(const uint8_t *row,bool aligned,int32_t *a,int32_t *b)
{
#if defined(__csky__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
 uint16_t word;
 if(aligned) {
  memcpy(&word,__builtin_assume_aligned(row,2),sizeof word);
  *a=(int32_t)((uint32_t)word<<20)>>20;
  *b=(int32_t)(int8_t)row[2]*16+(word>>12);
 } else {
  memcpy(&word,__builtin_assume_aligned(row+1,2),sizeof word);
  *a=((int32_t)((uint32_t)word<<28)>>20)+row[0];
  *b=(int32_t)((uint32_t)word<<16)>>20;
 }
#else
 (void)aligned;
 lpc12_expand_pair(row,a,b);
#endif
}

static M17_TX_HOT void lpc12_expand_row(int16_t *out, const uint8_t *in)
{
 for (unsigned i = 0; i < lpc_endpoint_order; i += 2, in += 3) {
  int32_t a, b;
  lpc12_expand_pair(in, &a, &b);
  out[i] = (int16_t)a;
  out[i + 1] = (int16_t)b;
 }
}

static const uint8_t *lpc12_packed_row(const lpc12_codebook *book, unsigned row)
{
 return &book->packed[(row - lpc12_first_rows) * lpc12_packed_row_bytes];
}

static const int16_t *lpc12_read_row(const lpc12_codebook *book, unsigned index,
                                     int16_t row[lpc_endpoint_order])
{
 if (index < lpc12_first_rows)
  return book->first[index];
 lpc12_expand_row(row, lpc12_packed_row(book, index));
 return row;
}
#else
typedef int16_t lpc12_codebook[lpc_endpoint_order];
#define LPC12_ABSOLUTE lpc_endpoint_absolute
#define LPC12_RESIDUAL lpc_endpoint_residual
#define lpc12_read_row(book, index, row) ((void)(row), (book)[index])
#endif

static void lpc12_seed(lpc_spectral_vector vector, const lpc_spectral_vector previous, bool predictive)
{
 for (unsigned i = 0; i < lpc_endpoint_order; i++)
  vector[i] = predictive ? (4 * previous[i] + lpc_endpoint_mean[i] + 2) / 5 : 0;
}

#ifndef RSVC1200_KERNELS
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
#endif

#ifndef DM32_LPC12_PACKED
static unsigned lpc12_search_weighted(const int32_t *target,
                                     const int16_t (*row)[lpc_endpoint_order],
                                     unsigned entries, const uint8_t *weights)
{
 unsigned best = 0, limit = UINT_MAX;
 for (unsigned k = 0; k < entries; k++, row++) {
#ifdef RSVC1200_KERNELS
  unsigned error = 0;
  error += lpc12_weighted_term(target[0] - (*row)[0], weights[0]) +
           lpc12_weighted_term(target[1] - (*row)[1], weights[1]);
  if (error >= limit)
   continue;
  error += lpc12_weighted_term(target[2] - (*row)[2], weights[2]) +
           lpc12_weighted_term(target[3] - (*row)[3], weights[3]);
  if (error >= limit)
   continue;
  error += lpc12_weighted_term(target[4] - (*row)[4], weights[4]) +
           lpc12_weighted_term(target[5] - (*row)[5], weights[5]) +
           lpc12_weighted_term(target[6] - (*row)[6], weights[6]) +
           lpc12_weighted_term(target[7] - (*row)[7], weights[7]);
  if (error >= limit)
   continue;
  error += lpc12_weighted_term(target[8] - (*row)[8], weights[8]) +
           lpc12_weighted_term(target[9] - (*row)[9], weights[9]) +
           lpc12_weighted_term(target[10] - (*row)[10], weights[10]) +
           lpc12_weighted_term(target[11] - (*row)[11], weights[11]);
#else
  unsigned error = 0;
  for (unsigned i = 0; i < lpc_endpoint_order && error < limit; i++)
   error += lpc12_weighted_term(target[i] - (*row)[i], weights[i]);
#endif
  if (error < limit) {
   limit = error;
   best = k;
  }
 }
 return best;
}
#endif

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

#ifndef RSVC1200_KERNELS
static unsigned lpc12_search_unpacked(const int32_t *target,
                                     const int16_t (*row)[lpc_endpoint_order], unsigned entries)
{
 /* The central frequencies reject more candidates early. Keep the row
  * order so equal distances still select the first codeword. */
 unsigned best_error = UINT_MAX, best = 0;
 for (unsigned k = 0; k < entries; k++, row++) {
  unsigned error = lpc12_partial_error(target, *row, 6, 8);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 4, 6);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 2, 4);
  if (error >= best_error) continue;
  error += lpc12_partial_error(target, *row, 8, 10);
  error += lpc12_partial_error(target, *row, 10, 12);
  error += lpc12_partial_error(target, *row, 0, 2);
  if (error < best_error) {
   best_error = error;
   best = k;
  }
 }
 return best;
}

#endif

#ifdef DM32_LPC12_PACKED
static inline unsigned lpc12_weighted_pair(const int32_t *target,const uint8_t *weights,
                                          const uint8_t *row,bool aligned)
{
 int32_t a,b;
 lpc12_read_pair(row,aligned,&a,&b);
 return lpc12_weighted_term(target[0]-a,weights[0])+lpc12_weighted_term(target[1]-b,weights[1]);
}

static unsigned lpc12_search_weighted(const int32_t *target, const uint8_t *row,
                                     unsigned entries, const uint8_t *weights)
{
 unsigned best = 0, limit = UINT_MAX;
 for (unsigned k = 0; k < entries; k++, row += lpc12_packed_row_bytes) {
  unsigned error = lpc12_weighted_pair(target + 6, weights + 6, row + 9, false);
  if (error >= limit) continue;
  error += lpc12_weighted_pair(target + 4, weights + 4, row + 6, true);
  if (error >= limit) continue;
  error += lpc12_weighted_pair(target + 2, weights + 2, row + 3, false);
  if (error >= limit) continue;
  error += lpc12_weighted_pair(target + 8, weights + 8, row + 12, true);
  if (error >= limit) continue;
  error += lpc12_weighted_pair(target + 10, weights + 10, row + 15, false);
  if (error >= limit) continue;
  error += lpc12_weighted_pair(target, weights, row, true);
  if (error < limit) {
   limit = error;
   best = k;
  }
 }
 return best;
}

static inline unsigned lpc12_packed_pair_error(const int32_t *target,const uint8_t *packed,bool aligned)
{
 int32_t a,b;
 lpc12_read_pair(packed,aligned,&a,&b);
 const int32_t da = (target[0] - a) / 2;
 const int32_t db = (target[1] - b) / 2;
 return (unsigned)(da * da) + (unsigned)(db * db);
}

static unsigned lpc12_search_packed(const int32_t *target, const uint8_t *packed, unsigned entries)
{
 /* Each additional pair only increases the error. Unpack pairs just far
  * enough to reject a row, in the same order as the unpacked search. */
 unsigned best_error = UINT_MAX, best = 0;
 for (unsigned k = 0; k < entries; k++, packed += lpc12_packed_row_bytes) {
  unsigned error = lpc12_packed_pair_error(target + 6, packed + 9, false);
  if (error >= best_error) continue;
  error += lpc12_packed_pair_error(target + 4, packed + 6, true);
  if (error >= best_error) continue;
  error += lpc12_packed_pair_error(target + 2, packed + 3, false);
  if (error >= best_error) continue;
  error += lpc12_packed_pair_error(target + 8, packed + 12, true);
  if (error >= best_error) continue;
  error += lpc12_packed_pair_error(target + 10, packed + 15, false);
  if (error >= best_error) continue;
  error += lpc12_packed_pair_error(target, packed, true);
  if (error < best_error) {
   best_error = error;
   best = k;
  }
 }
 return best;
}
#endif

#ifdef RSVC_LPC_SPLIT_FINAL
#include "3200/lpc12_split_final.h"
#endif

#if defined(RSVC_PRUNE_ABSOLUTE_LSF)
/* A bound on the final absolute stage lets an already better predictor
 * end the search. The monotone spacing clamp keeps each reconstructed
 * frequency between the two clamped limits, even when a limit moves
 * because an earlier frequency had to be moved. */
static bool absolute_lsf_excluded(const lpc_spectral_vector target,
                                  const lpc_spectral_vector current,
                                  const uint8_t *weights,unsigned limit)
{
 int32_t lowest=0,highest=0;
 unsigned bound=0;
 for(unsigned j=0;j<lpc_endpoint_order;j++) {
  const int32_t floor=current[j]+absolute_lsf_minimum[j];
  const int32_t ceiling=current[j]+absolute_lsf_maximum[j];
  const int32_t maximum=4000*8-(lpc_endpoint_order-j)*25*8;
  lowest=floor>lowest+200?floor:lowest+200;
  highest=ceiling>highest+200?ceiling:highest+200;
  if(lowest>maximum)lowest=maximum;
  if(highest>maximum)highest=maximum;
  const int32_t delta=target[j]<lowest?lowest-target[j]:target[j]>highest?target[j]-highest:0;
  const int32_t half=delta/2;
  bound+=weights?lpc12_weighted_term(delta,weights[j]):(unsigned)(half*half);
  /* Equal final errors still prefer the absolute codebook. */
  if(bound>limit)return true;
 }
 return false;
}
#endif

#ifndef RSVC1200_KERNELS
static bool lpc12_search(const lpc_spectral_vector target, const lpc12_codebook *book,
                         lpc_spectral_vector reconstructed, unsigned *indices, unsigned stages,
                         unsigned uniform_width, const uint8_t *weights,bool predictive
#ifdef RSVC_PRUNE_ABSOLUTE_LSF
                         ,unsigned limit
#endif
                         )
{
 lpc_spectral_vector residual;
 for (unsigned i = 0; i < lpc_endpoint_order; i++)
  residual[i] = target[i] - reconstructed[i];

 unsigned offset = 0;
 for (unsigned stage = 0; stage < stages; stage++) {
#ifdef RSVC_LPC_SPLIT_FINAL
  if(stage==lpc12_stages-1) {
   const lpc12_split_book *split=&lpc12_split_modes[predictive];
   indices[stage]=lpc12_search_split(reconstructed,residual,weights,split);
   break;
  }
#endif
  const unsigned entries = 1u << (uniform_width ? uniform_width : lpc12_endpoint_stage_bits(stage,predictive));
  unsigned best;
#ifdef DM32_LPC12_PACKED
  if (weights && stage >= 2)
   best = lpc12_search_weighted(residual, lpc12_packed_row(book, offset), entries, weights);
  else
   best = offset ? lpc12_search_packed(residual, lpc12_packed_row(book, offset), entries)
                 : lpc12_search_unpacked(residual, book->first, entries);
#else
  if (weights && stage >= 2)
   best = lpc12_search_weighted(residual, book + offset, entries, weights);
  else
   best = lpc12_search_unpacked(residual, book + offset, entries);
#endif
  int16_t scratch[lpc_endpoint_order];
  const int16_t *row = lpc12_read_row(book, offset + best, scratch);
  for (unsigned i = 0; i < lpc_endpoint_order; i++) {
   residual[i] -= row[i];
   reconstructed[i] += row[i];
  }
  indices[stage] = best;
  offset += entries;
#ifdef RSVC_PRUNE_ABSOLUTE_LSF
  /* A close predictor is more likely to make the bound worthwhile. */
  if(!predictive&&stage==2u&&limit<=240000u&&
     absolute_lsf_excluded(target,reconstructed,weights,limit))return false;
#endif
 }
 lpc12_bound(reconstructed);
 return true;
}


static void lpc12_encode_endpoint(uint8_t *bits, unsigned *at, lpc_spectral_vector previous,
                                 const lpc_spectral_vector target, bool allow_prediction,
                                 const uint8_t *weights)
{
 lpc_spectral_vector absolute, predicted;
 unsigned absolute_indices[lpc12_stages], predicted_indices[lpc12_stages];
#ifdef RSVC_PRUNE_ABSOLUTE_LSF
 unsigned limit=UINT_MAX;
 if(allow_prediction) {
  lpc12_seed(predicted,previous,true);
  lpc12_search(target,LPC12_RESIDUAL,predicted,predicted_indices,lpc12_stages,0,weights,true,UINT_MAX);
  limit=weights?lpc12_weighted_error(target,predicted,weights):lpc12_error(target,predicted);
 }
 lpc12_seed(absolute,previous,false);
 const bool complete=lpc12_search(target,LPC12_ABSOLUTE,absolute,absolute_indices,
                                 lpc12_stages,0,weights,false,limit);
 const bool predictive=allow_prediction&&(!complete||limit<
             (weights?lpc12_weighted_error(target,absolute,weights):lpc12_error(target,absolute)));
#else
 lpc12_seed(absolute, previous, false);
 lpc12_search(target, LPC12_ABSOLUTE, absolute, absolute_indices,lpc12_stages,0,weights,false);
 bool predictive = false;
 if (allow_prediction) {
  lpc12_seed(predicted, previous, true);
  lpc12_search(target, LPC12_RESIDUAL, predicted, predicted_indices,lpc12_stages,0,weights,true);
  if (weights)
   predictive = lpc12_weighted_error(target, predicted, weights) <
                lpc12_weighted_error(target, absolute, weights);
  else
   predictive = lpc12_error(target, predicted) < lpc12_error(target, absolute);
 }
#endif
 const unsigned *indices = predictive ? predicted_indices : absolute_indices;
 for (unsigned stage = 0; stage < lpc12_stages; stage++)
  rsvc_pack(bits, at, (int)indices[stage], lpc12_endpoint_stage_bits(stage,predictive));
 unsigned mode_bit = lpc12_prediction_bit;
 rsvc_pack(bits, &mode_bit, predictive, 1);
 memcpy(previous, predictive ? predicted : absolute, sizeof(lpc_spectral_vector));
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
#ifdef RSVC_LPC_SPLIT_FINAL
  if(stage==lpc12_stages-1) {
   lpc12_apply_split(previous,&lpc12_split_modes[predictive],index);
   break;
  }
#endif
  int16_t row[lpc_endpoint_order];
  const int16_t *coefficients = lpc12_read_row(book, offset + index, row);
  for (unsigned i = 0; i < lpc_endpoint_order; i++) previous[i] += coefficients[i];
  offset += 1u << width;
 }
 lpc12_bound(previous);
}
#endif
