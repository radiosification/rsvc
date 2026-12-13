/* SPDX-License-Identifier: GPL-3.0-only */
#include "codec_core.h"
#define RSVC_PRUNE_ABSOLUTE_LSF
#include "rsvc_2400_lpc.h"
#include "voicing.h"
#include <assert.h>
#include "noise_envelope.h"

/* Midpoint log-power corrections in Q16 for fully unvoiced frames. */
static const int32_t gain_steps[]={ -261247, -152394, -87082, -38099, 0, 38099, 87082, 152394 };

static unsigned select_midpoint_gain(int32_t target)
{
 unsigned best=0;
 int32_t minimum=INT32_MAX;
 for(unsigned j=0;j<sizeof gain_steps/sizeof gain_steps[0];j++) {
  const int32_t delta=target-gain_steps[j];
  const int32_t d=delta<0?-delta:delta;
  if(d<minimum){best=j;minimum=d;}
 }
 return best;
}

void rsvc2400_encoder_init(rsvc2400_encoder *s)
{
 rsvc_init_encoder(s,lpc_endpoint_mean);
}

void rsvc2400_decoder_init(rsvc2400_decoder *s)
{
 rsvc_init_decoder(s,lpc_endpoint_mean);
}

bool rsvc2400_decode(rsvc2400_decoder *s,int16_t *speech,const uint8_t *bits)
{
 unsigned at=0;
 unsigned wi,ei;
 rsvc_unpack_pitch_gain(bits,&at,&wi,&ei);
 const unsigned pair=rsvc_voicing_pairs[(unsigned)rsvc_unpack(bits,&at,rsvc_voicing_index_bits)];
 lpc12_decode_endpoint(bits,&at,s->previous_endpoint);
 assert(at==lpc12_prediction_bit);
 const int32_t gain=pair?0:gain_steps[wi>>4];
 const unsigned noise_code=pair?0:wi&15u;
 s->diffuse_noise=!pair&&(wi&8u);
 if(!pair)wi=0;
 const bool voiced=rsvc_synthesize_frame_20ms(s,speech,wi,ei,pair>>5,pair&31u,NULL,gain);
 apply_noise_envelope(speech,noise_code&7u,noise_code>>3);
 return voiced;
}

M17_TX_HOT void rsvc2400_encode(rsvc2400_encoder *s,uint8_t *bits,const int16_t *speech)
{
 rsvc_frame_parameters frame;
 lpc_spectral_vector target;
 int16_t prefix[midpoint_prefix_samples];
 rsvc_analyze_frame_20ms(s,speech,&frame,target,prefix);
 memset(bits,0,RSVC2400_BYTES);
 unsigned at=0;
 const unsigned mask_index=rsvc_encode_voicing_pair(frame.first_mask,frame.last_mask);
 const int32_t endpoint_gain=rsvc_gain_from_index(frame.gain);
 int32_t measured=0;
 lpc_spectral_vector actual_middle;
 uint8_t middle_weights[spectral_order];
 const bool valid_middle=rsvc_analyze_midpoint_envelope(s,prefix,&frame,actual_middle,middle_weights,&measured);
 const unsigned pair=rsvc_voicing_pairs[mask_index];
 /* Fit the coded endpoint to both measured centers. Moving the target
  * sends no additional bits and follows the decoder's interpolation. */
 if(s->have_endpoint&&frame.valid_lsp&&valid_middle) {
  const int32_t numerator=rsvc_2400_midpoint_numerator(endpoint_gain-s->previous_gain);
  for(unsigned j=0;j<spectral_order;j++) {
   const int32_t previous=s->previous_endpoint[j];
   const int32_t predicted=previous+(target[j]-previous)*numerator/16;
   const int32_t difference=(actual_middle[j]-predicted)/5;
   const int32_t limit=(middle_weights[j]+1)*256;
   target[j]+=difference< -limit?-limit:difference>limit?limit:difference;
  }
  lpc12_bound(target);
 }
 unsigned pitch=frame.pitch;
 if(!pair) {
  /* The pitch field carries midpoint gain and noise timing in unvoiced frames. */
  const unsigned bright=is_bright_noise(s->filtered_speech);
  const int32_t predicted=(s->previous_gain+endpoint_gain)/2;
  pitch=(select_midpoint_gain(measured-predicted)<<4)|(bright<<3)|
         choose_noise_envelope(s->filtered_speech,bright);
 }
 rsvc_pack_pitch_gain(bits,&at,pitch,frame.gain);
 s->previous_gain=endpoint_gain;
 rsvc_pack(bits,&at,mask_index,rsvc_voicing_index_bits);
 lpc12_encode_endpoint(bits,&at,s->previous_endpoint,target,
                        s->have_endpoint&&frame.valid_lsp,frame.weights);
 assert(at==lpc12_prediction_bit);
 s->have_endpoint=true;
}
