/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include <stdint.h>

enum { rsvc_random15_max = 32767 };

static inline unsigned rsvc_random15(uint32_t *state)
{
    *state = *state * UINT32_C(1103515245) + UINT32_C(12345);
    return (*state >> 16) & rsvc_random15_max;
}
