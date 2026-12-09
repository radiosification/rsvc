/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "codec_core.h"
#define RSVC_LPC_SPLIT_FINAL
#include "lpc12_predictive.h"
#include "midpoint_envelope_book.h"
#include "voicing.h"
#include <assert.h>

enum { midpoint_bits = 6, midpoint_middle_bit = 53, voicing_bit = 55, midpoint_tail_bit = 62 };

static void midpoint_prediction(lpc_spectral_vector midpoint,const lpc_spectral_vector previous,
                                 const lpc_spectral_vector current)
{
 for(unsigned j=0;j<spectral_order;j++)midpoint[j]=(previous[j]+current[j])/2;
}

static void correct_midpoint(lpc_spectral_vector result,const lpc_spectral_vector midpoint,unsigned index)
{
 for(unsigned j=0;j<spectral_order;j++)result[j]=midpoint[j]+rsvc_midpoint_envelope_book[index][j];
 lpc12_bound(result);
}

static unsigned select_midpoint(const lpc_spectral_vector target,const lpc_spectral_vector midpoint,
                                 const uint8_t weights[spectral_order])
{
 const unsigned neutral=lpc12_weighted_error(target,midpoint,weights);
 unsigned best=0,lowest=neutral;
 for(unsigned index=1;index<(1u<<midpoint_bits);index++) {
  unsigned error=0;
  for(unsigned j=0;j<spectral_order&&error<lowest;j++)
   error+=lpc12_weighted_term(target[j]-midpoint[j]-rsvc_midpoint_envelope_book[index][j],weights[j]);
  if(error<lowest) {
   lowest=error;
   best=index;
  }
 }
 if(best) {
  lpc_spectral_vector corrected;
  correct_midpoint(corrected,midpoint,best);
  if(lpc12_weighted_error(target,corrected,weights)>=neutral)best=0;
 }
 return best;
}

void rsvc3200_encoder_init(rsvc3200_encoder *s)
{
 rsvc_init_encoder(s,lpc_endpoint_mean);
}

void rsvc3200_decoder_init(rsvc3200_decoder *s)
{
 rsvc_init_decoder(s,lpc_endpoint_mean);
}

bool rsvc3200_decode(rsvc3200_decoder *s,int16_t *speech,const uint8_t *bits)
{
 unsigned head=0,middle=midpoint_middle_bit,tail=midpoint_tail_bit;
 const unsigned high=rsvc_unpack_binary(bits,&head,2);
 const unsigned mid=rsvc_unpack_binary(bits,&middle,2);
 const unsigned low=rsvc_unpack_binary(bits,&tail,2);
 const unsigned correction=rsvc_gray_to_binary((high<<4)|(mid<<2)|low);
 lpc_spectral_vector previous;
 if(correction)memcpy(previous,s->previous_endpoint,sizeof previous);

 unsigned at=2;
 unsigned wi,ei;
 rsvc_unpack_pitch_gain(bits,&at,&wi,&ei);
 lpc12_decode_endpoint(bits,&at,s->previous_endpoint);
 at=voicing_bit;
 const unsigned pair=rsvc_voicing_pairs[(unsigned)rsvc_unpack(bits,&at,rsvc_voicing_index_bits)];

 lpc_spectral_vector midpoint,corrected;
 if(correction) {
  midpoint_prediction(midpoint,previous,s->previous_endpoint);
  correct_midpoint(corrected,midpoint,correction);
 }
 return rsvc_synthesize_frame_20ms(s,speech,wi,ei,pair>>5,pair&31u,correction?corrected:NULL);
}

M17_TX_HOT void rsvc3200_encode(rsvc3200_encoder *s,uint8_t *bits,const int16_t *speech)
{
 rsvc_frame_parameters frame;
 lpc_spectral_vector target,previous;
 int16_t midpoint_prefix[midpoint_prefix_samples];
 rsvc_analyze_frame_20ms(s,speech,&frame,target,midpoint_prefix);
 memcpy(previous,s->previous_endpoint,sizeof previous);
 memset(bits,0,RSVC3200_BYTES);
 unsigned at=2;
 rsvc_pack_pitch_gain(bits,&at,frame.pitch,frame.gain);
 const bool allow_prediction=s->have_endpoint&&frame.valid_lsp;
 lpc12_encode_endpoint(bits,&at,s->previous_endpoint,target,allow_prediction,frame.weights);
 unsigned correction=0;
 lpc_spectral_vector mid_target,midpoint;
 uint8_t weights[spectral_order];
 if(allow_prediction&&
    rsvc_analyze_midpoint_envelope(s,midpoint_prefix,&frame,mid_target,weights)) {
  midpoint_prediction(midpoint,previous,s->previous_endpoint);
  correction=select_midpoint(mid_target,midpoint,weights);
 }
 s->have_endpoint=true;

 /* Gray-code the complete midpoint index before splitting it across the packet. */
 assert(at==midpoint_middle_bit);
 const unsigned midpoint_code=rsvc_binary_to_gray(correction);
 unsigned head=0,tail=midpoint_tail_bit;
 rsvc_pack_binary(bits,&head,midpoint_code>>4,2);
 rsvc_pack_binary(bits,&at,(midpoint_code>>2)&3u,2);
 rsvc_pack_binary(bits,&tail,midpoint_code&3u,2);
 const unsigned index=rsvc_encode_voicing_pair(frame.first_mask,frame.last_mask);
 rsvc_pack(bits,&at,index,rsvc_voicing_index_bits);
 assert(at==lpc12_prediction_bit);
}
