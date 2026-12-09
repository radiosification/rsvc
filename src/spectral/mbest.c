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

#include <string.h>

#include "mbest.h"

void rsvc_spectral_mbest_insert(struct MBEST *mbest, int index[], float error) {
    int                i, found;
    struct MBEST_LIST *list    = mbest->list;
    int                entries = mbest->entries;

    found = 0;
    for(i=0; i<entries && !found; i++)
	if (error < list[i].error) {
	    found = 1;
            memmove(&list[i+1], &list[i], sizeof(struct MBEST_LIST) * (entries - i - 1));
            memcpy(&list[i].index[0], &index[0], sizeof(int) * MBEST_STAGES);
	    list[i].error = error;
	}
}

void rsvc_spectral_search_weighted(const float  *cb, float vec[], float w[], int k,int m, struct MBEST *mbest, int index[])

{
    float   e;
    int     i,j;
    float   diff;

    for(j=0; j<m; j++) {
	e = 0.0;
	for(i=0; i<k; i++) {
            diff = cb[j*k+i]-vec[i];
            e += diff*w[i] * diff*w[i];
	}
	index[0] = j;
	rsvc_spectral_mbest_insert(mbest, index, e);
    }
}
