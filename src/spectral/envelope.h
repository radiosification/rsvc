/* RSVC modifications recorded on 2026-12-09 for the 600 bit/s integration. */

/*
  Copyright David Rowe 2017

  All rights reserved.

  This program is free software; you can redistribute it and/or modify
  it under the terms of the GNU Lesser General Public License version 2.1, as
  published by the Free Software Foundation.  This program is
  distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or
  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
  License for more details.

  You should have received a copy of the GNU Lesser General Public License
  along with this program; if not, see <http://www.gnu.org/licenses/>.
*/

#pragma once

#include "fft.h"

#define NEWAMP1_GRID29_K    29  /* narrowband Codec2 450 frequency grid */
#define NEWAMP1_PHASE_NFFT 128   /* size of FFT used for phase synthesis            */
#define NEWAMP1_K           20   /* rate K vector length                            */
#define NEWAMP1_VQ_MBEST_DEPTH 5 /* how many candidates we keep for each stage of mbest search */

void rsvc_spectral_grid_init(float frequencies[NEWAMP1_GRID29_K]);
float rsvc_spectral_decode_pitch(C2CONST *c2const, int index, int bits);
void rsvc_spectral_interp_para(float y[], float xp[], float yp[], int np, float x[], int n);
float rsvc_spectral_ftomel(float fHz);
void rsvc_spectral_mel_sample_freqs_kHz(float rate_K_sample_freqs_kHz[], int K, float mel_start, float mel_end);
void rsvc_spectral_resample_const_rate_f(C2CONST *c2const, MODEL *model, float rate_K_vec[], float rate_K_sample_freqs_kHz[], int K);
void rsvc_spectral_post_filter_newamp1(float vec[], float sample_freq_kHz[], int K, float pf_gain);
void rsvc_spectral_interp_Wo_v(float Wo_[], int L_[], int voicing_[], float Wo1, float Wo2, int voicing1, int voicing2);
void rsvc_spectral_resample_rate_L(C2CONST *c2const, MODEL *model, float rate_K_vec[], float rate_K_sample_freqs_kHz[], int K);
void rsvc_spectral_determine_phase(C2CONST *c2const, COMP H[], MODEL *model, int Nfft, rsvc_float_fft_cfg fwd_cfg, rsvc_float_fft_cfg inv_cfg);
