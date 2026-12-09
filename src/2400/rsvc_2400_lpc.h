/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "rsvc_2400_books.h"
#define lpc_endpoint_absolute lpc12_absolute
#define lpc_endpoint_residual lpc12_residual

enum { lpc12_stages = 4, lpc12_prediction_bit = 47 };

static unsigned lpc12_endpoint_stage_bits(unsigned stage,bool predictive)
{
 (void)predictive;
 return stage == 0 ? 8 : 7;
}

#include "lpc_endpoint.h"
