/* SPDX-License-Identifier: GPL-3.0-or-later */
#pragma once
#include <stdint.h>

void rsvc_pack(uint8_t *bits, unsigned *at, unsigned field, unsigned width);
int rsvc_unpack(const uint8_t *bits, unsigned *at, unsigned width);
