/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include <stdint.h>

extern const uint16_t rsvc_voicing_pairs[64];
extern const uint8_t rsvc_voicing_index[1024];

static inline unsigned rsvc_encode_voicing_pair(unsigned first, unsigned last)
{
 return rsvc_voicing_index[(first << 5) | last];
}
