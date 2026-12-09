/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "lpc12_split_books.h"

enum { lpc12_split_size = 6, lpc12_split_lower_count = 256, lpc12_split_upper_count = 128 };

typedef struct {
 const int16_t (*lower)[lpc12_split_size];
 const int16_t (*upper)[lpc12_split_size];
} lpc12_split_book;

static const lpc12_split_book lpc12_split_modes[2]={
 {lpc12_split_absolute_lower,lpc12_split_absolute_upper},
 {lpc12_split_predictive_lower,lpc12_split_predictive_upper},
};

static unsigned lpc12_search_half(const int32_t *target,const uint8_t *weights,
                                  const int16_t (*rows)[lpc12_split_size],unsigned count)
{
 unsigned best=0,lowest=UINT_MAX;
 for(unsigned index=0;index<count;index++) {
  unsigned error=0;
  for(unsigned j=0;j<lpc12_split_size && error<lowest;j++)
   error+=lpc12_weighted_term(target[j]-rows[index][j],weights[j]);
  if(error<lowest) {
   best=index;
   lowest=error;
  }
 }
 return best;
}

static void lpc12_apply_split(lpc_spectral_vector vector,const lpc12_split_book *book,unsigned index)
{
 const unsigned lower=index / lpc12_split_upper_count;
 const unsigned upper=index % lpc12_split_upper_count;
 for(unsigned j=0;j<lpc12_split_size;j++) {
  vector[j]+=book->lower[lower][j];
  vector[j+lpc12_split_size]+=book->upper[upper][j];
 }
}

static unsigned lpc12_search_split(lpc_spectral_vector vector,const lpc_spectral_vector residual,
                                   const uint8_t *weights,const lpc12_split_book *book)
{
 static const uint8_t unweighted[lpc_endpoint_order]={0};
 if(!weights)weights=unweighted;
 const unsigned lower=lpc12_search_half(residual,weights,book->lower,lpc12_split_lower_count);
 const unsigned upper=lpc12_search_half(residual+lpc12_split_size,weights+lpc12_split_size,
                                         book->upper,lpc12_split_upper_count);
 const unsigned index=lower*lpc12_split_upper_count+upper;
 lpc12_apply_split(vector,book,index);
 return index;
}
