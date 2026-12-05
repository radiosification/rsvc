/* SPDX-License-Identifier: GPL-3.0-or-later */
/* High product bits using only 32-bit multiplies. CK803S's generic 64-bit
 * runtime also computes cross terms for two full 64-bit inputs. */
#pragma once
#include <stdint.h>
static inline uint32_t m17_product_hi(uint32_t a,uint32_t b,uint32_t *low) {
 uint32_t al=a&65535,ah=a>>16,bl=b&65535,bh=b>>16;
 uint32_t lo=al*bl,t=ah*bl+(lo>>16);
 uint32_t m=(t&65535)+al*bh;
 *low=(m<<16)|(uint16_t)lo;
 return ah*bh+(t>>16)+(m>>16);
}
static inline uint32_t m17_umul_shift30(uint32_t a,uint32_t b) {
 uint32_t low,high=m17_product_hi(a,b,&low);return (high<<2)|(low>>30);
}
static inline uint32_t m17_smul_shift(int32_t a,int32_t b,unsigned shift) {
 if(!shift)return (uint32_t)a*(uint32_t)b;
 /* Sign-extend just the high halves. The cross terms plus the 16-bit
  * carries fit in int32_t, so there is no final sign correction. */
 const int32_t ah=a>>16,bh=b>>16;
 const uint32_t al=(uint16_t)a,bl=(uint16_t)b,lo=al*bl;
 const int32_t t=ah*(int32_t)bl+(int32_t)(lo>>16);
 const int32_t middle=(int32_t)(uint16_t)t+(int32_t)al*bh;
 const int32_t high=ah*bh+(t>>16)+(middle>>16);
 const uint32_t lower=shift<16?(((uint32_t)middle<<16)|(uint16_t)lo)>>shift:
                              (uint32_t)(uint16_t)middle>>(shift-16);
 return ((uint32_t)high<<(32-shift))|lower;
}

static inline int64_t rsvc_mul_wide(int32_t a, int32_t b)
{
#ifdef __csky__
    uint32_t low;
    uint32_t high = m17_product_hi((uint32_t)a, (uint32_t)b, &low);
    /* Correct the unsigned product's high word for signed operands. */
    high -= (uint32_t)(a >> 31) & (uint32_t)b;
    high -= (uint32_t)(b >> 31) & (uint32_t)a;
    return (int64_t)(int32_t)high * (INT64_C(1) << 32) + low;
#else
    return (int64_t)a * b;
#endif
}

/* Floor a sample times a Q15 coefficient in [-32768, 32768].
 * The unsigned sum preserves the low word for the positive overflow case. */
static inline int32_t rsvc_mul_q15(int32_t sample, int32_t coefficient)
{
    const uint32_t whole = (uint32_t)(sample >> 15) * (uint32_t)coefficient;
    const int32_t fraction = (int32_t)((uint32_t)sample & 32767u) * coefficient;
    return (int32_t)(whole + (uint32_t)(fraction >> 15));
}
