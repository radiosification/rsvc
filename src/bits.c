/* SPDX-License-Identifier: GPL-3.0-only */
/*
  Copyright (C) 2010 Perens LLC <bruce@perens.com>

  All rights reserved.

  This program is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License version 3, as
  published by the Free Software Foundation.  This program is
  distributed in the hope that it will be useful, but WITHOUT ANY
  WARRANTY; without even the implied warranty of MERCHANTABILITY or
  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public
  License for more details.

  You should have received a copy of the GNU General Public License
  along with this program; if not, see <http://www.gnu.org/licenses/>.
*/

/* Derived from Codec2 by David Rowe VK5DGR and contributors.
 * GNU GPL version 3 applies to this copy under section 3 of LGPL 2.1.
 * RSVC changes recorded 2026-12-05 include adapting the bit-packing API.
 */
#include "quantise.h"

static inline unsigned int binary_to_gray(unsigned int x)
{
	return x ^ (x >> 1);
}

static inline unsigned int gray_to_binary(unsigned int g)
{
	g ^= g >> 16;
	g ^= g >> 8;
	g ^= g >> 4;
	g ^= g >> 2;
	g ^= g >> 1;
	return g;
}

void rsvc_pack(
	uint8_t *bitArray,		/* The output bit array. */
	unsigned int *bitIndex, /* Index into the string in BITS, not bytes. */
	unsigned int field,		/* The bit field to be packed. */
	unsigned int fieldWidth /* Width of the field in BITS, not bytes. */
)
{
	/* Convert to Gray code if multi-bit */
	if (fieldWidth > 1)
		field = binary_to_gray(field);

	do
	{
		unsigned int bI = *bitIndex;
		unsigned int bitsLeft = 8 - (bI & 0x7);
		unsigned int sliceWidth = bitsLeft < fieldWidth ? bitsLeft : fieldWidth;
		unsigned int wordIndex = bI >> 3;

		bitArray[wordIndex] |=
			(uint8_t)((field >> (fieldWidth - sliceWidth)) << (bitsLeft - sliceWidth));

		*bitIndex = bI + sliceWidth;
		fieldWidth -= sliceWidth;

	} while (fieldWidth != 0);
}

int rsvc_unpack(
	const uint8_t *bitArray, /* The input bit string. */
	unsigned int *bitIndex,	 /* Index into the string in BITS, not bytes. */
	unsigned int fieldWidth	 /* Width of the field in BITS, not bytes. */
)
{
	static const uint8_t mask8[9] = {
		0x00, 0x01, 0x03, 0x07, 0x0F,
		0x1F, 0x3F, 0x7F, 0xFF};

	unsigned int field = 0;
	unsigned int origWidth = fieldWidth;

	do
	{
		unsigned int bI = *bitIndex;
		unsigned int bitsLeft = 8 - (bI & 0x7);
		unsigned int sliceWidth = bitsLeft < fieldWidth ? bitsLeft : fieldWidth;

		field |= (((bitArray[bI >> 3] >> (bitsLeft - sliceWidth)) &
				   mask8[sliceWidth])
				  << (fieldWidth - sliceWidth));

		*bitIndex = bI + sliceWidth;
		fieldWidth -= sliceWidth;
	} while (fieldWidth != 0);

	return (origWidth > 1) ? gray_to_binary(field) : field;
}
