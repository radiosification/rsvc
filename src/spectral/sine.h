/* RSVC modifications recorded on 2026-12-09 for the 600 bit/s integration. */

/*---------------------------------------------------------------------------*\

  FILE........: sine.h
  AUTHOR......: David Rowe
  DATE CREATED: 1/11/94

  Header file for sinusoidal analysis and synthesis functions.

\*---------------------------------------------------------------------------*/

/*
  Copyright (C) 2009 David Rowe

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

#ifndef __SINE__
#define __SINE__

#include <stdint.h>

#include "defines.h"
#include "comp.h"
#include "fft.h"

C2CONST rsvc_spectral_c2const_create(int Fs, float framelength_ms);

void rsvc_spectral_make_analysis_window(const C2CONST *c2const, float w[]);
void rsvc_spectral_dft_speech(const C2CONST *c2const, rsvc_float_fft_cfg fft_fwd_cfg,
                              COMP Sw[], const int16_t Sn[], const float w[]);
void rsvc_spectral_estimate_amplitudes(MODEL *model, COMP Sw[]);
void rsvc_spectral_make_synthesis_window(C2CONST *c2const, float Pn[]);
void rsvc_spectral_synthesise(int n_samp, rsvc_float_fftr_cfg fftr_inv_cfg, float Sn_[], MODEL *model, float Pn[], int shift);

#endif
