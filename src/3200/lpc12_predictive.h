/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once

#ifndef DM32_LPC12_PACKED
#include "lpc12_vector_books.h"
#define lpc_endpoint_absolute lpc12_absolute
#define lpc_endpoint_residual lpc12_residual
#endif

#ifdef RSVC_LPC_SPLIT_FINAL
enum { lpc12_stages = 4 };
#else
enum { lpc12_stages = 5 };
#endif
enum { lpc12_prediction_bit = 61 };

#ifndef RSVC1200_KERNELS
static unsigned lpc12_endpoint_stage_bits(unsigned stage,bool predictive)
{
 (void)predictive;
#ifdef RSVC_LPC_SPLIT_FINAL
 return stage < lpc12_stages - 1 ? 8 : 15;
#else
 return stage < lpc12_stages - 1 ? 8 : 7;
#endif
}

#endif

#include "lpc_endpoint.h"
