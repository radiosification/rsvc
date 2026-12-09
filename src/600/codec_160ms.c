/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "rsvc.h"

/* Compile the shared spectral packet implementation with the 600 bps
 * format, codebooks and public symbols. */
#define RSVC700_SAMPLES RSVC600_SAMPLES
#define RSVC700_BYTES RSVC600_BYTES
#define rsvc700_encoder rsvc600_encoder
#define rsvc700_decoder rsvc600_decoder
#define rsvc700_encode_context rsvc600_encode_context
#define rsvc700_decode_context rsvc600_decode_context
#define rsvc700_encoder_init rsvc600_encoder_init
#define rsvc700_decoder_init rsvc600_decoder_init
#define rsvc700_encoder_destroy rsvc600_encoder_destroy
#define rsvc700_decoder_destroy rsvc600_decoder_destroy
#define rsvc700_encode rsvc600_encode
#define rsvc700_decode rsvc600_decode

#include "../spectral_packet/codec_160ms.c"
