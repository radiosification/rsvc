/* SPDX-License-Identifier: GPL-3.0-only */
#pragma once
#include <stdint.h>

/* Keep the hottest transmit routines in SRAM on the radio. */
#if defined(__csky__)
#define M17_TX_HOT __attribute__((section(".m17_hot")))
#else
#define M17_TX_HOT
#endif

void rsvc_ifft(const int32_t *, const int32_t *, int32_t *);
void rsvc_ifft_harmonics(const int32_t *, const int32_t *, int32_t *, unsigned last);
void rsvc_ifft_harmonics256(const int32_t *, const int32_t *, int32_t *, unsigned last);
void rsvc_ifft_window(const int32_t *, const int32_t *, int32_t *);
int rsvc_fft(const int32_t *, int32_t *, int32_t *);
int rsvc_fft64(const int32_t *, int32_t *, int32_t *);
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
void rsvc_lpc_response_grid(const int32_t taps[13], int32_t real[129], int32_t imag[129]);
#endif
void rsvc_lpc_response(const int32_t [13], unsigned, int32_t *, int32_t *);
#if !defined(RSVC_RATE) || RSVC_RATE == 2400
void rsvc_lpc_response_expanded(const int32_t [13], unsigned, int32_t *, int32_t *);
#endif
