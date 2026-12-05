/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once
#include <stdint.h>

void rsvc_ifft(const int32_t *, const int32_t *, int32_t *);
void rsvc_ifft_harmonics(const int32_t *, const int32_t *, int32_t *, unsigned last);
void rsvc_ifft_window(const int32_t *, const int32_t *, int32_t *);
int rsvc_fft(const int32_t *, int32_t *, int32_t *);
int rsvc_fft64(const int32_t *, int32_t *, int32_t *);
void rsvc_lpc_response(const int32_t [13], unsigned, int32_t *, int32_t *);
