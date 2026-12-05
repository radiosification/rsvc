/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#include "rsvc_2400_books.h"
enum { lpc_endpoint_order = 12 };
#define lpc_endpoint_mean lpc12_mean
#define lpc_endpoint_absolute lpc12_absolute
#define lpc_endpoint_residual lpc12_residual

enum { lpc12_stages = 4, lpc12_prediction_bit = 47 };
/* Preserve the existing 2400 preference for predictive envelopes. */
enum { lpc12_absolute_weight = 11, lpc12_predictive_weight = 10 };
typedef int32_t lpc_spectral_vector[lpc_endpoint_order];

static unsigned lpc12_stage_bits(unsigned stage)
{
 return stage == 0 ? 8 : 7;
}

static unsigned lpc12_endpoint_stage_bits(unsigned stage,bool predictive)
{
 (void)predictive;
 return lpc12_stage_bits(stage);
}

#include "lpc_endpoint.h"
