/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "codec_core.h"
#include "rsvc_2400_lpc.h"
#include "voicing.h"
#include <assert.h>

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
 return rsvc_synthesize_frame_20ms(s,speech,wi,ei,pair>>5,pair&31u,0);
}

M17_TX_HOT void rsvc2400_encode(rsvc2400_encoder *s,uint8_t *bits,const int16_t *speech)
{
 rsvc_frame_parameters frame;
 lpc_spectral_vector target;
 rsvc_analyze_frame_20ms(s,speech,&frame,target,NULL);
 memset(bits,0,RSVC2400_BYTES);
 unsigned at=0;
 rsvc_pack_pitch_gain(bits,&at,frame.pitch,frame.gain);
 const unsigned mask_index=rsvc_encode_voicing_pair(frame.first_mask,frame.last_mask);
 rsvc_pack(bits,&at,mask_index,rsvc_voicing_index_bits);
 lpc12_encode_endpoint(bits,&at,s->previous_endpoint,target,
                        s->have_endpoint&&frame.valid_lsp,frame.weights);
 assert(at==lpc12_prediction_bit);
 s->have_endpoint=true;
}
