/* SPDX-License-Identifier: GPL-3.0-only */
#include "codec_core.h"
#define RSVC_LPC_SPLIT_FINAL
#include "lpc12_predictive.h"
#include "midpoint_envelope_book.h"
#include "voicing.h"
#include <assert.h>
#include "noise_envelope.h"

enum { midpoint_bits = 6, midpoint_middle_bit = 53, voicing_bit = 55, midpoint_tail_bit = 62 };

/* Midpoint log-power corrections in Q16 for two unvoiced halves. */
static const int32_t unvoiced_gain[8]={-195934,-108853,-54426,-21771,0,32656,76197,141509};

static unsigned choose_unvoiced_gain(int32_t target)
{
 unsigned best=0;
 int32_t minimum=INT32_MAX;
 for(unsigned index=0;index<8;index++) {
  const int32_t delta=target-unvoiced_gain[index];
  const int32_t error=delta<0?-delta:delta;
  if(error<minimum){minimum=error;best=index;}
 }
 return best;
}

static unsigned midpoint_context(unsigned first,unsigned last)
{
 return ((first&1u)<<1)|(last&1u);
}

static void midpoint_prediction(lpc_spectral_vector midpoint,const lpc_spectral_vector previous,
                                 const lpc_spectral_vector current)
{
 for(unsigned j=0;j<spectral_order;j++)midpoint[j]=(previous[j]+current[j])/2;
}

static void correct_midpoint(lpc_spectral_vector result,const lpc_spectral_vector midpoint,
                             const int16_t row[spectral_order+1])
{
 for(unsigned j=0;j<spectral_order;j++)result[j]=midpoint[j]+row[j];
 lpc12_bound(result);
}

static unsigned midpoint_gain_error(int32_t target,int32_t estimate)
{
 const int32_t difference=(target-estimate)/768;
 return (unsigned)(difference*difference);
}

static unsigned select_midpoint(const lpc_spectral_vector target,const lpc_spectral_vector midpoint,
                                const uint8_t weights[spectral_order],int32_t gain,unsigned context,bool unvoiced)
{
 const unsigned neutral=lpc12_weighted_error(target,midpoint,weights)+midpoint_gain_error(gain,0);
 unsigned best=0,lowest=neutral;
 lpc_spectral_vector residual;
 for(unsigned j=0;j<spectral_order;j++)residual[j]=target[j]-midpoint[j];
 const int16_t (*book)[spectral_order+1]=unvoiced?rsvc_unvoiced_midpoint_book:rsvc_joint_midpoint_book[context];
 for(unsigned index=1;index<(1u<<midpoint_bits);index++) {
  const int16_t *row=book[index];
  unsigned error=midpoint_gain_error(gain,(int32_t)row[spectral_order]*256);
  for(unsigned j=0;j<spectral_order&&error<lowest;j++)
   error+=lpc12_weighted_term(residual[j]-row[j],weights[j]);
  if(error<lowest){lowest=error;best=index;}
 }
 if(best) {
  const int16_t *row=book[best];
  lpc_spectral_vector corrected;
  correct_midpoint(corrected,midpoint,row);
  const unsigned error=lpc12_weighted_error(target,corrected,weights)+midpoint_gain_error(gain,(int32_t)row[spectral_order]*256);
  if(error>=neutral)best=0;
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
#if !defined(RSVC_RATE)
 s->mode3200=true;
#endif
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

 const int32_t midpoint_detail=pair?0:unvoiced_gain[wi>>4];
 /* Fully unvoiced packets use the four remaining pitch bits for noise timing. */
 const unsigned noise_code=pair?0:wi&15u;
 if(!pair)wi=0;
 const unsigned context=midpoint_context(pair>>5,pair&31u);
 const int16_t *row=pair?rsvc_joint_midpoint_book[context][correction]:rsvc_unvoiced_midpoint_book[correction];
 const int32_t midpoint_gain=pair?(int32_t)row[spectral_order]*256:midpoint_detail;
 lpc_spectral_vector midpoint,corrected;
 if(correction) {
  midpoint_prediction(midpoint,previous,s->previous_endpoint);
  correct_midpoint(corrected,midpoint,row);
 }
 const bool voiced=rsvc_synthesize_frame_20ms(s,speech,wi,ei,pair>>5,pair&31u,
                                               correction?corrected:NULL,midpoint_gain);
 apply_noise_envelope(speech,noise_code);
 return voiced;
}

M17_TX_HOT void rsvc3200_encode(rsvc3200_encoder *s,uint8_t *bits,const int16_t *speech)
{
 rsvc_frame_parameters frame;
 lpc_spectral_vector target,previous;
 int16_t midpoint_prefix[midpoint_prefix_samples];
 rsvc_analyze_frame_20ms(s,speech,&frame,target,midpoint_prefix);
 memcpy(previous,s->previous_endpoint,sizeof previous);
 memset(bits,0,RSVC3200_BYTES);
 unsigned at=14;
 const unsigned index=rsvc_encode_voicing_pair(frame.first_mask,frame.last_mask);
 const unsigned pair=rsvc_voicing_pairs[index];
 const bool allow_prediction=s->have_endpoint&&frame.valid_lsp;
 lpc12_encode_endpoint(bits,&at,s->previous_endpoint,target,allow_prediction,frame.weights);
 unsigned correction=0;
 int32_t log_gain=0;
 lpc_spectral_vector mid_target,midpoint;
 uint8_t weights[spectral_order];
 const bool valid_midpoint=rsvc_analyze_midpoint_envelope(s,midpoint_prefix,&frame,mid_target,weights,&log_gain);
 const int32_t endpoint_gain=rsvc_gain_from_index(frame.gain);
 const int32_t predicted_gain=(s->previous_gain+endpoint_gain)/2;
 const int32_t gain_target=log_gain-predicted_gain;
 const unsigned detail=pair?0:choose_unvoiced_gain(gain_target);
 const unsigned pitch=pair?frame.pitch:choose_noise_envelope(s->filtered_speech)|(detail<<4);
 if(allow_prediction&&valid_midpoint) {
  midpoint_prediction(midpoint,previous,s->previous_endpoint);
  const unsigned context=midpoint_context(frame.first_mask,frame.last_mask);
  correction=select_midpoint(mid_target,midpoint,weights,pair?gain_target:0,context,!pair);
 }
 unsigned pitch_field=2;
 rsvc_pack_pitch_gain(bits,&pitch_field,pitch,frame.gain);
 s->previous_gain=endpoint_gain;
 s->have_endpoint=true;

 /* Gray-code the midpoint correction before splitting it across the packet. */
 assert(at==midpoint_middle_bit);
 const unsigned midpoint_code=rsvc_binary_to_gray(correction);
 unsigned head=0,tail=midpoint_tail_bit;
 rsvc_pack_binary(bits,&head,midpoint_code>>4,2);
 rsvc_pack_binary(bits,&at,(midpoint_code>>2)&3u,2);
 rsvc_pack_binary(bits,&tail,midpoint_code&3u,2);
 rsvc_pack(bits,&at,index,rsvc_voicing_index_bits);
 assert(at==lpc12_prediction_bit);
}
