/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once

#include <stdbool.h>
#include <stdint.h>

/* Describe local noise timing independently of the packet's scalar gain. */
static bool noise_envelope_features(const int16_t *speech,int16_t shape[8])
{
 uint32_t peak=0;
 int32_t previous=(int32_t)speech[0]>>5;
 int32_t sum=0;
 for(unsigned block=0;block<8;block++) {
  uint32_t power=16;
  for(unsigned j=20*block;j<20*(block+1);j++) {
   const int32_t next=(int32_t)speech[j]>>5;
   const int32_t high=next-previous;
   power+=(uint32_t)(high*high);
   previous=next;
  }
  if(power>peak)peak=power;
  const unsigned log=31u-__builtin_clz(power);
  const unsigned fraction=(power<<(31-log))>>25;
  shape[block]=(int16_t)(64*log+fraction-64);
  sum+=shape[block];
 }
 for(unsigned block=0;block<8;block++)shape[block]-=(int16_t)(sum/8);
 return peak>=2500;
}

static inline unsigned search_noise_envelope(const int16_t *speech,
                                             const int16_t centers[][8],unsigned count)
{
 int16_t shape[8];
 if(!noise_envelope_features(speech,shape))return 0;
 unsigned best=0;
 uint32_t lowest=UINT32_MAX;
 for(unsigned k=0;k<count;k++) {
  uint32_t score=0;
  for(unsigned j=0;j<8;j++) {
   const int32_t delta=(int32_t)shape[j]-centers[k][j];
   score+=(uint32_t)(delta*delta);
  }
  if(score<lowest){lowest=score;best=k;}
 }
 return best;
}

/* Interpolate the eight Q15 gain offsets, returning to unity at frame edges. */
static void scale_noise_envelope(int16_t *speech,const int16_t correction[8])
{
 const int32_t unity_q15=32768;
 for(unsigned block=0;block<9;block++) {
  const unsigned start=block?20*block-10:0;
  const unsigned stop=block==8?160:20*block+10;
  const int32_t left=block?correction[block-1]:0;
  const int32_t right=block<8?correction[block]:0;
  const int32_t slope=(right-left)/(int32_t)(stop-start);
  int32_t gain=unity_q15+left;
  for(unsigned j=start;j<stop;j++) {
   const int32_t result=((int32_t)speech[j]*gain)>>15;
   speech[j]=(int16_t)(result>32767?32767:result< -32767?-32767:result);
   gain+=slope;
  }
 }
}
