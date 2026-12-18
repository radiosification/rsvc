/* SPDX-License-Identifier: GPL-3.0-only */
/* Derived from the DM-32 M17 fixed-point codec, M17 Project's Codec2-mod,
 * and Codec2 by David Rowe VK5DGR and contributors. GNU GPL version 3
 * applies to the incorporated LGPL 2.1 code under section 3 of that license.
 *
 * RSVC changes recorded 2026-12-05 include fixed-point analysis and synthesis
 * updates for the 2400 bit/s codec.
 * On 2026-12-08, RSVC integrated shared pitch tracking and updated fixed-point
 * analysis and synthesis for the 1200, 2400, and 3200 bit/s modes.
 *
 * LSP/pitch use turns in Q32, LPC coefficients Q22, amplitudes/PCM Q8,
 * unit phasors Q15 and log2 powers Q16. Envelope powers share a per-frame
 * scale to preserve formant peaks without per-operation soft floats. */
#include "codec_core.h"
#include "fixed_codec.h"
#include <fixed_tables.h>
#include "wide_math.h"
#include "pitch_tracker.h"
#include "random_phase.h"
#include <string.h>
#include <limits.h>
#include <stdbool.h>

#ifndef RSVC1200_KERNELS
#include "noise_suppression.h"
#endif

#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
#define RSVC_SPARSE_LPC
#endif

enum { synthesis_q = 20, postfilter_divisor = 5, noise_grid_hold_halves = 2 };
enum { noise_grid_wo = 26843546u, noise_grid_harmonics = 0x80000000u / noise_grid_wo,
       first_noise_floor = 1049 };


/* Q30 powers of 0.998 and 0.996 for LPC bandwidth expansion. */
static const int32_t clean_lpc_bandwidth[2][spectral_order+1]={
 {1073741824,1071594340,1069451152,1067312249,1065177625,1063047270,
  1060921175,1058799333,1056681734,1054568371,1052459234,1050354315,1048253607},
 {1073741824,1069446857,1065169069,1060908393,1056664759,1052438100,
  1048228348,1044035435,1039859293,1035699856,1031557056,1027430828,1023321105}
};

static int32_t mul(int32_t a,int32_t b,unsigned q) {
 return (int32_t)m17_smul_shift(a,b,q);
}
static int32_t cosine(uint32_t phase) {
 unsigned at=phase>>20,f=(phase>>4)&65535;
 int32_t a=c2_cos[at],delta=c2_cos[at+1]-a;
 return a+mul(delta,(int32_t)f,16);
}
static int32_t log2q(uint32_t x) {
 if(!x)return -40*65536;
 unsigned e=31-__builtin_clz(x),m=(x<<(31-e))&0x7fffffff;
 unsigned at=m>>23,f=(m>>7)&65535;
 return (int32_t)e*65536+c2_log[at]+((c2_log[at+1]-c2_log[at])*(int32_t)f>>16);
}
static uint32_t exp2q(int32_t x) {
 int e=x>>16;unsigned f=(uint32_t)x&65535,at=f>>8;
 uint32_t m=c2_exp[at]+((c2_exp[at+1]-c2_exp[at])*(f&255)>>8);
 if(e>=31)return INT32_MAX;
 if(e>=24)return m<<(e-24);
 if(e< -7)return 0;
 return m>>(24-e);
}
static int32_t logadd(int32_t a,int32_t b) {
 if(a<b){int32_t t=a;a=b;b=t;}
 unsigned d=(unsigned)(a-b);if(d>=16*65536)return a;
 unsigned at=d>>11,f=d&2047;
 return a+c2_logadd[at]+((c2_logadd[at+1]-c2_logadd[at])*(int32_t)f>>11);
}
static uint32_t random_phase(uint32_t *seed) {
 return rsvc_random15(seed)*131076u; /* 2^32/32767, rounded; same Codec2 PRNG sequence. */
}
static void lsp_lpc(const uint32_t *lsp,int32_t ak[spectral_order+1]) {
 int32_t freq[spectral_order],w[2*spectral_order+2]={0};
 for(unsigned i=0;i<spectral_order;i++)freq[i]=cosine(lsp[i]);
 int32_t x1=1<<synthesis_q,x2=1<<synthesis_q;
 for(unsigned j=0;j<=spectral_order;j++) {
  for(unsigned i=0;i<spectral_order/2;i++) {
   int32_t *p=w+4*i;
   int32_t y1=x1-mul(freq[2*i],p[0],29)+p[1];
   int32_t y2=x2-mul(freq[2*i+1],p[2],29)+p[3];
   p[1]=p[0];p[3]=p[2];p[0]=x1;p[2]=x2;x1=y1;x2=y2;
  }
  ak[j]=(x1+w[2*spectral_order])/2+(x2-w[2*spectral_order+1])/2;
  w[2*spectral_order]=x1;w[2*spectral_order+1]=x2;x1=x2=0;
 }
}
static inline int32_t spectrum_midpoint(int32_t previous,int32_t current)
{
 /* Average without overflowing the sum or difference. On an odd
  * midpoint, round toward the earlier even bin, as before. */
 const int32_t different=previous^current;
 const int32_t floor=(previous&current)+(different>>1);
 return floor+((previous>current)&(different&1));
}

/* OR-ing the magnitudes preserves the highest set bit for normalization. */
static void spectrum(const int32_t ak[spectral_order+1],int32_t re[129],int32_t im[129],int32_t power[256]
#ifdef RSVC_SPARSE_LPC
                     , bool use_fft
#endif
                     ) {
 uint32_t peak=1;int32_t q[spectral_order+1];
 for(unsigned j=0;j<=spectral_order;j++){uint32_t a=ak[j]<0?0u-(uint32_t)ak[j]:(uint32_t)ak[j];peak|=a;}
 int shift=8-__builtin_clz(peak); /* largest coefficient in [2^23,2^24). */
 for(unsigned j=0;j<=spectral_order;j++)q[j]=shift>=0?ak[j]>>shift:(int32_t)((uint32_t)ak[j]<<-shift);
 /* Keep only the evaluated bins. Synthesis interpolates a complex
  * response at an odd bin if a harmonic actually uses it. */
#ifdef RSVC_SPARSE_LPC
 int32_t local_re[129], local_im[129];
 int32_t *grid_re = re ? re : local_re;
 int32_t *grid_im = im ? im : local_im;
 if (use_fft) rsvc_lpc_response_grid(q, grid_re, grid_im);
#endif
 const unsigned bins=re?257:256;
 for(unsigned k=0;k<bins;k+=2) {
  int32_t r,i;
#ifdef RSVC_SPARSE_LPC
  if (use_fft) {
   r = grid_re[k / 2];
   i = grid_im[k / 2];
  } else
#endif
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
  if(!re)rsvc_lpc_response_expanded(q,k,&r,&i);
  else
#endif
   rsvc_lpc_response(q,k,&r,&i);
  if(k<256){
   uint32_t a=r<0?0u-(uint32_t)r:(uint32_t)r,b=i<0?0u-(uint32_t)i:(uint32_t)i;
   const uint32_t peak=a|b;int down=peak?17-__builtin_clz(peak):0;if(down<0)down=0;
   a>>=down;b>>=down;
   int32_t p=log2q(a*a+b*b)+2*(down+shift-synthesis_q)*65536;
   power[k]=logadd(p,-1306235); /* log2(1e-6) floor from Codec2. */
  }
  if(re){re[k/2]=r;im[k/2]=i;}
 }
}
static uint32_t envelope_at_edge(const int32_t power[257],uint32_t edge)
{
 const unsigned bin=edge>>23;
 if(bin>=256)return (uint32_t)power[256];
 uint32_t sum=(uint32_t)power[bin];
 const unsigned fraction=(edge>>15)&255u;
 sum+=((uint32_t)(power[bin+1]-power[bin])*fraction)>>8;
 return sum;
}

static inline bool decoder_is_3200(const rsvc_decoder *s)
{
#ifdef RSVC1200_KERNELS
 (void)s;
 return false;
#elif defined(RSVC_RATE)
 (void)s;
 return RSVC_RATE == 3200;
#else
 return s->mode3200;
#endif
}

/* Convert integrated LPC power and Q16 log2 power gain to Q8 amplitude. */
static inline int32_t envelope_amplitude(uint32_t power,int32_t gain)
{
 if(!power)return 0;
 const int32_t amplitude=(int32_t)exp2q((log2q(power)+gain)/2+8*65536);
 return amplitude>33554431?33554431:amplitude;
}

static void sample_envelope(const int32_t power[257],uint32_t wo,int L,int32_t gain,int32_t amp[81],
                            bool narrow,bool center_weighted)
{
 /* Adjacent harmonics share an edge. Subtracting cumulative power at
  * the two edges retains the separate rounding of their fractions. */
 uint32_t edge=(wo>>1)+4194304u;
 uint32_t previous=envelope_at_edge(power,edge);
 for(int m=1;m<=L;m++) {
  edge+=wo;
  const uint32_t next=envelope_at_edge(power,edge);
  uint32_t sum=next-previous;
  /* Narrow the LPC envelope measurement at widely spaced harmonics. */
  const uint32_t minimum_pitch=((UINT64_C(157)<<32)+RSVC_SAMPLE_RATE/2)/RSVC_SAMPLE_RATE;
  const uint32_t upper_edge=((UINT64_C(1700)<<32)+RSVC_SAMPLE_RATE/2)/RSVC_SAMPLE_RATE;
  const uint32_t weighting_pitch=((UINT64_C(145)<<32)+RSVC_SAMPLE_RATE/2)/RSVC_SAMPLE_RATE;
  if(center_weighted && wo>=weighting_pitch && edge<upper_edge) {
   /* Blend a measurement from the center half of the harmonic band
    * with its full-band power. Preserve the original weighting at the edges. */
   const uint32_t center=edge-wo/2,quarter=wo/4;
   const uint32_t inner=envelope_at_edge(power,center+quarter)-envelope_at_edge(power,center-quarter);
   const int32_t extra=(int32_t)(2u*inner)-(int32_t)sum;
   int32_t weight=32;
   /* Fade the center weighting over the first 32 Hz of pitch and last 250 Hz of analysis. */
   const int32_t rise=(int32_t)((wo-weighting_pitch)>>19);
   const int32_t fall=(int32_t)((upper_edge-edge)>>22);
   if(weight>rise)weight=rise;
   if(weight>fall)weight=fall;
   sum=(uint32_t)(((int64_t)sum*128+(int64_t)weight*extra+64)>>7);
  } else if(!center_weighted && narrow && wo>=minimum_pitch && edge<upper_edge) {
   const uint32_t center=edge-wo/2,quarter=wo/4;
   const uint32_t inner=envelope_at_edge(power,center+quarter)-envelope_at_edge(power,center-quarter);
   sum=(uint32_t)(((uint64_t)sum*84u+(uint64_t)inner*88u+64u)>>7);
  }
  previous=next;
  amp[m]=envelope_amplitude(sum,gain);
 }
}

#ifndef RSVC1200_KERNELS
static int32_t scale_tilt_tap(int32_t tap,int32_t correction,int32_t reciprocal,unsigned shift)
{
 /* The normalized reciprocal represents a factor of at least one, so
  * an overflowing difference already saturates the scaled result. */
 int32_t difference;
 if(__builtin_sub_overflow(tap,correction,&difference))return tap<0?INT32_MIN:INT32_MAX;
 return rsvc_clamp32(rsvc_mul_wide(difference,reciprocal)>>shift);
}

/* Step down the LPC polynomial to its first reflection coefficient. Use
 * one normalized reciprocal per order, shared by the mirrored tap pairs. */
#ifdef __csky__
__attribute__((noinline,optimize("Os")))
#endif
static int32_t spectral_tilt(int32_t lpc[spectral_order+1])
{
 const int32_t one=1<<synthesis_q;
 for(unsigned order=spectral_order;order>1;order--) {
  const int32_t reflection=lpc[order];
  if(reflection<=-one||reflection>=one)return 0;
  const uint32_t denominator=(1<<30)-mul(reflection,reflection,2*synthesis_q-30);
  const unsigned normalization=__builtin_clz(denominator);
  const int32_t reciprocal=(int32_t)((UINT64_C(1)<<(60-normalization))/denominator);
  const unsigned shift=30-normalization;
  for(unsigned j=1;j<=order/2;j++) {
   const unsigned mirror=order-j;
   const int32_t left=lpc[j],right=lpc[mirror];
   lpc[j]=scale_tilt_tap(left,mul(reflection,right,synthesis_q),reciprocal,shift);
   if(j!=mirror)lpc[mirror]=scale_tilt_tap(right,mul(reflection,left,synthesis_q),reciprocal,shift);
  }
 }
 return lpc[1]>-one&&lpc[1]<0?lpc[1]/2:0;
}
#endif

static int32_t spectral_envelope(rsvc_decoder *s,int32_t ak[spectral_order+1],
                                 int32_t re[129],int32_t im[129])
{
 int32_t *pw=s->envelope_power;
 int32_t ag[spectral_order+1],a[256];
 for(unsigned j=0;j<=spectral_order;j++)ag[j]=ak[j]>>j;
#ifdef RSVC_SPARSE_LPC
 const bool use_fft = decoder_is_3200(s);
 spectrum(ak, re, im, a, use_fft);
 spectrum(ag, NULL, NULL, pw, use_fft);
#else
 spectrum(ak,re,im,a);spectrum(ag,0,0,pw);
#endif
#ifndef RSVC1200_KERNELS
 /* Apply tilt before normalizing power and sampling the harmonics. */
 const int32_t base_tilt=-spectral_tilt(ak);
 const int32_t tilt=base_tilt<=200000?base_tilt/3:66666+(base_tilt-200000)/8;
#endif
 int32_t maxinv=INT32_MIN,maxpw=INT32_MIN;
 for(unsigned k=0;k<256;k+=2) {
  const int32_t inverse=-a[k];
  pw[k]=inverse+(pw[k]-a[k])/postfilter_divisor;
#ifndef RSVC1200_KERNELS
  pw[k]+=(int32_t)k*tilt/512;
#endif
  a[k]=inverse;
  if(inverse>maxinv)maxinv=inverse;
  if(pw[k]>maxpw)maxpw=pw[k];
 }
 uint32_t before=0,after=0;
 for(unsigned k=0;k<256;k+=2) {
  before+=2*exp2q(a[k]-maxinv+20*65536);
  const uint32_t power=exp2q(pw[k]-maxpw+20*65536);
#ifdef RSVC1200_KERNELS
  pw[k]=(int32_t)power;
#else
  s->envelope_even_power[k/2]=(int32_t)power;
#endif
  after+=2*power;
 }
#ifdef RSVC1200_KERNELS
 /* Convert interpolated power to cumulative power in place. The even
  * sample at k+2 is read before that slot is reused for the prefix sum. */
 int32_t even=pw[0],sum=0;
 pw[0]=0;
 for(unsigned k=0;k<256;k+=2) {
  const int32_t next=k<254?pw[k+2]:even;
  int32_t lower=even,upper=even+(next-even)/2;
  sum+=lower;pw[k+1]=sum;
  sum+=upper;pw[k+2]=sum;
  even=next;
 }
#endif
 return log2q(before)-log2q(after)+maxinv-20*65536;
}

#ifndef RSVC1200_KERNELS
static inline int32_t accumulate_envelope_pair(int32_t power[2],int32_t sum,int32_t even,int32_t next)
{
 sum+=even;
 power[0]=sum;
 sum+=even+(next-even)/2;
 power[1]=sum;
 return sum;
}

static void cumulative_envelope(rsvc_decoder *s,int32_t remove)
{
 const int32_t *raw=s->envelope_even_power;
 int32_t *power=s->envelope_power;
 int32_t sum=0,even=raw[0];
 unsigned k=1;
 power[0]=0;
 if(remove) {
  for(;k<noise_first_bin/2;k++) {
   const int32_t next=raw[k];
   sum=accumulate_envelope_pair(power+2*k-1,sum,even,next);
   even=next;
  }
  for(;k<=noise_last_bin/2;k++) {
   const int32_t next=attenuate_noise_bin(raw[k],remove);
   sum=accumulate_envelope_pair(power+2*k-1,sum,even,next);
   even=next;
  }
 }
 for(;k<128;k++) {
  const int32_t next=raw[k];
  sum=accumulate_envelope_pair(power+2*k-1,sum,even,next);
  even=next;
 }
 power[255]=sum+even;
 power[256]=sum+2*even;
}
#endif

/* Return the same gain for sampling individual FFT bins in unvoiced hops. */
static int32_t amplitudes(rsvc_decoder *s,const uint32_t lsp[spectral_order],uint32_t wo,int L,int32_t energy,
                       int32_t re[129],int32_t im[129],int32_t amp[81],
                       uint32_t background_power_q12
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
                       ,uint32_t periodic_pitch,int32_t *periodic_amp
#endif
                       )
{
 int32_t *pw=s->envelope_power;
 bool same=s->envelope_valid;
 for(unsigned j=0;j<spectral_order;j++) {
  /* Cosine interpolation uses only the top 28 phase bits. */
  const uint32_t key=lsp[j]>>4;
  same&=s->envelope_key[j]==key;
  s->envelope_key[j]=key;
 }
 if(!same) {
  int32_t ak[spectral_order+1];
  lsp_lpc(lsp,ak);
  s->envelope_gain=spectral_envelope(s,ak,re,im);
  s->envelope_valid=true;
 }
 const int32_t gain=energy+s->envelope_gain;
#ifdef RSVC1200_KERNELS
 (void)background_power_q12;
#else
 const int32_t remove=noise_subtraction(background_power_q12,gain);
 /* A new gain or noise estimate can change attenuation even when the
  * quantized LSPs and their unattenuated spectrum match the last hop. */
 if(!same || remove!=s->envelope_remove) {
  cumulative_envelope(s,remove);
  s->envelope_remove=remove;
 }
#endif
 const bool narrow=!decoder_is_3200(s);
#ifdef RSVC1200_KERNELS
 const bool center_weighted=false;
#else
 const bool center_weighted=!narrow;
#endif
 sample_envelope(pw,wo,L,gain,amp,narrow,center_weighted);
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
 if(periodic_amp)
  sample_envelope(pw,periodic_pitch,L,gain,periodic_amp,narrow,center_weighted);
#endif
 return gain;
}
static int16_t q8_to_pcm(int32_t sample) {
    const int32_t pcm = sample / 256;
    return pcm > 32767 ? 32767 : pcm < -32767 ? -32767 : (int16_t)pcm;
}
static uint32_t sample_peak(const int32_t *samples, unsigned count) {
 uint32_t peak=0;
 for(unsigned j=0;j<count;j++) {
  uint32_t magnitude=samples[j]<0?0u-(uint32_t)samples[j]:(uint32_t)samples[j];
  if(magnitude>peak)peak=magnitude;
 }
 return peak;
}

typedef struct {
 int32_t re,im;
} periodic_harmonic;

static uint32_t add_periodic(int32_t pcm[80],rsvc_pitch_glide glide,const int32_t *cycle,int32_t mean,unsigned cycle_size) {
 /* Integrate a linear pitch ramp at sample midpoints. Keep 16 fractional
  * bits below the Q32 phase increment for the duration of the ramp. */
 int64_t rate=((int64_t)glide.end-glide.start)*65536/80;
 int64_t pitch=(int64_t)glide.start*65536+rate/2;
 uint64_t phase=(uint64_t)glide.phase<<16;
 const unsigned shift=cycle_size==256?24:23;
 for(unsigned j=0;j<80;j++) {
  uint32_t position=(uint32_t)(phase>>16);
  unsigned index=position>>shift,frac=(position>>(shift-15))&32767u;
  int32_t a=cycle[index],b=cycle[(index+1)&(cycle_size-1)];
  /* Reserve headroom for the overlap-add before the PCM peak limiter. */
  int64_t mixed=(int64_t)pcm[j]+a+rsvc_mul_q15(b-a,(int32_t)frac)-mean;
  if(mixed>INT32_MAX/2)mixed=INT32_MAX/2;
  if(mixed<INT32_MIN/2)mixed=INT32_MIN/2;
  pcm[j]=(int32_t)mixed;
  phase+=(uint64_t)pitch;
  pitch+=rate;
 }
 return (uint32_t)(phase>>16);
}

static uint32_t synthesize_periodic(rsvc_decoder *s,int32_t pcm[512],rsvc_pitch_glide left,rsvc_pitch_glide right,
                                    const periodic_harmonic harmonics[81],int count,
                                    int32_t r[257],int32_t i[257]) {
 /* One IFFT in harmonic-number space produces a single cycle. Read it
  * at the same pitch trajectory in both overlapping synthesis windows. */
#if defined(RSVC_RATE) && RSVC_RATE == 3200
 int32_t cycle[256];
#else
 int32_t cycle[512];
#endif
 const unsigned cycle_size=decoder_is_3200(s)?256:512;
 uint32_t max_wo=left.start>left.end?left.start:left.end;
 if(right.start>max_wo)max_wo=right.start;
 if(right.end>max_wo)max_wo=right.end;
 r[0]=i[0]=0;
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
 const bool shifted_taper=decoder_is_3200(s)&&right.start>=69793219u&&right.end>=69793219u;
#endif
 unsigned last=0;
 uint32_t harmonic_wo=max_wo;
 for(int m=1;m<=count && harmonic_wo<0x80000000u;m++,harmonic_wo+=max_wo) {
  last=(unsigned)m;
  r[m]=harmonics[m].re;
  i[m]=harmonics[m].im;
  /* Bandlimit for the fastest part of the glide and taper near Nyquist. */
  int32_t weight=32768;
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
  if(shifted_taper) {
   if(harmonic_wo>0x70000000u) {
    weight=(int32_t)(((0x80000000u-harmonic_wo)>>13));
    weight+=rsvc_mul_q15(weight,32768-weight)/2;
   }
  } else
#endif
  if(harmonic_wo>0x70000000u)weight=(int32_t)((0x80000000u-harmonic_wo)>>13);
  if(weight!=32768) {
   r[m]=rsvc_mul_q15(r[m],weight);
   i[m]=rsvc_mul_q15(i[m],weight);
  }
 }
 if(cycle_size==256)rsvc_ifft_harmonics256(r,i,cycle,last);
 else rsvc_ifft_harmonics(r,i,cycle,last);
 int64_t sum=0;
 for(unsigned j=0;j<cycle_size;j+=2) {
  int32_t a=cycle[j],b=cycle[j+1];
  if(a>INT32_MAX/2)a=INT32_MAX/2;
  if(a<INT32_MIN/2)a=INT32_MIN/2;
  if(b>INT32_MAX/2)b=INT32_MAX/2;
  if(b<INT32_MIN/2)b=INT32_MIN/2;
  cycle[j]=a;
  cycle[j+1]=b;
  /* The two clamped samples add within the int32_t range. */
  sum+=(a+b);
 }
 /* The integer IFFT rounds intermediate stages, even with bin zero clear. */
 int32_t mean=(int32_t)(sum/(int32_t)cycle_size);
 add_periodic(pcm+432,left,cycle,mean,cycle_size);
 return add_periodic(pcm,right,cycle,mean,cycle_size);
}

#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
static inline int32_t interpolate_lpc_component(int32_t left,int32_t right,unsigned fraction)
{
 const int32_t next=(int32_t)fraction,previous=32-next;
 /* Interpolate the integer and fractional parts separately so two
  * opposite-signed grid values need no wide difference or product. */
 const int32_t integer=(left>>5)*previous+(right>>5)*next;
 const int32_t remainder=(int32_t)((uint32_t)left&31u)*previous+
                         (int32_t)((uint32_t)right&31u)*next;
 return integer+(remainder>>5);
}
#endif

static inline uint32_t advance_noise_phase(rsvc_decoder *s,uint32_t epoch,unsigned bin,unsigned old_bin)
{
 uint32_t phase=random_phase(&s->random);
 if(epoch>1 && s->noise_bin_epoch[old_bin]+1==epoch) {
  /* Keep a common phase history across unvoiced hops. When a voiced
   * component moves between bins, reduce jitter during the overlap. */
  int32_t jitter=(int32_t)phase/2;
  uint32_t advance=80u*old_bin;
  if(old_bin!=bin) {
   jitter/=2;
   /* At 1 kHz and above, advance at the mean frequency of the two bins. */
   if(bin>=64)advance=40u*(old_bin+bin);
  }
  const uint32_t hop_phase=advance<<23;
  phase=s->noise_phase[old_bin]+hop_phase+(uint32_t)jitter;
 }
 s->noise_bin_epoch[bin]=epoch;
 s->noise_phase[bin]=phase;
 return phase;
}

/* Use independent random phases on the full FFT grid to avoid a 20 ms
 * repeat in unvoiced speech. Seed each hop separately so the noise does
 * not consume the random sequence used by subsequent voiced bands. */
static bool broadband_noise(const int32_t power[257],int32_t gain,uint32_t epoch,
                             int32_t r[257],int32_t i[257])
{
 uint32_t seed=epoch*UINT32_C(2654435761);
 seed^=seed>>16;
 seed*=UINT32_C(2246822519);
 seed^=seed>>13;
 /* Draw once per bin, including the suppressed bin below 25 Hz. */
 (void)random_phase(&seed);
 bool active=false;
 for(unsigned k=2;k<=254;k++) {
  uint32_t band=(uint32_t)(power[k+1]-power[k]);
  /* The 25 and 3975 Hz edges each cover 90% of their boundary bin. */
  if(k==2||k==254)band=(9*band+5)/10;
  const uint32_t phase=random_phase(&seed);
  int32_t amplitude=envelope_amplitude(band,gain);
  if(!amplitude)continue;
  /* Retain the attenuation below 75 Hz. Only 30% of bin 5 falls
   * below the cutoff, so its Q15 amplitude factor is about sqrt(0.7). */
  if(k<5)amplitude=mul(amplitude,first_noise_floor,15);
  if(k==5)amplitude=mul(amplitude,27422,15);
  r[k]=rsvc_mul_q15(amplitude,cosine(phase)>>15);
  i[k]=rsvc_mul_q15(amplitude,cosine(phase-0x40000000u)>>15);
  active|=amplitude!=0;
 }
 return active;
}

/* Extra Q15 gain for independent unvoiced windows.
 * For incoming weight w, multiply the sum by 1 / sqrt(w*w + (1-w)*(1-w)).
 * Row 0 uses the cosine rise r, row 1 the delayed attack r - r*(1-r)/2. */
static const int16_t noise_overlap_boost[2][80]={
 {
  0,13,51,114,202,316,456,621,811,1028,
  1270,1538,1831,2150,2495,2865,3259,3678,4120,4584,
  5069,5574,6096,6633,7183,7741,8304,8868,9428,9978,
  10512,11024,11507,11955,12360,12715,13016,13256,13431,13537,
  13573,13537,13431,13256,13016,12715,12360,11955,11507,11024,
  10512,9978,9428,8868,8304,7741,7183,6633,6096,5574,
  5069,4584,4120,3678,3259,2865,2495,2150,1831,1538,
  1270,1028,811,621,456,316,202,114,51,13,
 },
 {
  0,6,25,57,102,159,230,315,413,526,
  654,796,955,1129,1321,1529,1756,2001,2265,2549,
  2854,3178,3524,3891,4280,4689,5120,5572,6043,6532,
  7038,7558,8090,8630,9175,9718,10254,10777,11279,11753,
  12189,12580,12917,13192,13397,13525,13573,13536,13415,13209,
  12923,12561,12130,11639,11096,10511,9894,9254,8599,7939,
  7282,6633,5998,5383,4792,4228,3694,3192,2725,2292,
  1896,1536,1214,929,683,474,303,171,76,19,
 },
};

static void synthesize(rsvc_decoder *s,int16_t *out,uint32_t start,uint32_t wo,int L,unsigned mask,
                       bool pitch_jump,bool delay_attack,const int32_t amp[81],const int32_t re[129],const int32_t im[129],
                       int32_t noise_gain
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
                       ,uint32_t sample_pitch
#endif
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
                       ,const int32_t *periodic_amp
#endif
                       ) {
 int32_t r[257]={0},i[257]={0},pcm[512];
 periodic_harmonic periodic[81];
 const bool voiced=mask!=0;
 /* Track the background and phase clock on the regular grid even when
  * the phase history temporarily follows the preceding voiced pitch. */
 const uint32_t clock_wo=voiced?wo:noise_grid_wo;
 if(!voiced) {
  uint32_t energy=1,amplitude_bits=1;
  for(int m=1;m<=noise_grid_harmonics;m++)amplitude_bits|=(uint32_t)amp[m];
  int eshift=19-__builtin_clz(amplitude_bits);if(eshift<0)eshift=0;
  for(int m=1;m<=noise_grid_harmonics;m++){uint32_t a=(uint32_t)amp[m]>>eshift;energy+=a*a;}
  /* Store the background estimate in log2 amplitude, Q16. */
  int32_t level=(log2q(energy)-log2q(noise_grid_harmonics))/2+(eshift-8)*65536;
  if(level<435412)s->bg+=(level-s->bg)/10; /* 40 dB power */
 }
 const uint32_t threshold=voiced?exp2q(s->bg+65312+8*65536):0; /* +6 dB amplitude */
 const uint32_t epoch=++s->synthesis_epoch;
 const uint32_t prior_wo=s->previous_glide.end;
 const uint32_t pitch_change=prior_wo>wo?prior_wo-wo:wo-prior_wo;
 const bool smooth_phase=epoch>1 && !pitch_jump && pitch_change<wo/8;
 rsvc_pitch_glide glide={s->phase,start,clock_wo};
 bool have_noise=false;
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
 /* Reduce sharp upper harmonics during quiet bass tails. */
 const bool quiet_bass=decoder_is_3200(s)&&(mask&1u)&&s->previous_half_voiced&&!pitch_jump&&!delay_attack&&
                     wo<40265318u&&s->last_pcm_peak<1280u;
#else
 const bool quiet_bass=false;
#endif
 uint32_t frequency=0;
 for(int m=1;m<=L;m++) {
  frequency+=wo;
  unsigned bin=(frequency+4194304u)>>23;
  if(bin>=256)bin=255;
  /* Broadband noise supplies the whole unvoiced spectrum. Only the
   * random phase history is needed for the next voiced window. */
  if(!voiced) {
   advance_noise_phase(s,epoch,bin,bin);
   continue;
  }
  int32_t harmonic=amp[m];
  const unsigned band = voicing_band(frequency);
  const bool periodic_band = (mask & (1u << band)) != 0;
#ifdef RSVC1200_KERNELS
  const uint32_t local_threshold=threshold;
#else
  /* Preserve weaker low harmonics through voiced speech at 2400 bit/s. */
  const uint32_t local_threshold=!decoder_is_3200(s)&&band<2&&s->previous_half_voiced?
                                threshold/2:threshold;
#endif
  const bool noise=!periodic_band || (uint32_t)harmonic<local_threshold;
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
  /* The endpoint spectrum determines which harmonics stay periodic.
   * Measure their levels near the middle of the glide. */
  if(periodic_amp&&!noise)harmonic=periodic_amp[m];
#endif
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 3200)
  if(quiet_bass&&!noise&&frequency>=1020054733u)harmonic-=harmonic/2;
#endif
  int32_t hr=0,hi=0;
  /* Only periodic harmonics need the LPC phase. */
  if(!noise) {
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
   /* Use the same analysis frequency for a harmonic's magnitude and phase. */
   const uint32_t phase_frequency=sample_pitch*(uint32_t)m;
   const unsigned matched_bin=(phase_frequency+4194304u)>>23;
   const unsigned response_bin=matched_bin>255u?255u:matched_bin;
#else
   const unsigned response_bin=bin;
#endif
   int32_t real,imag;
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
   if(!decoder_is_3200(s)&&phase_frequency<0x80000000u) {
    const unsigned at=phase_frequency>>24;
    const unsigned fraction=(phase_frequency>>19)&31u;
    real=interpolate_lpc_component(re[at],re[at+1],fraction);
    imag=interpolate_lpc_component(im[at],im[at+1],fraction);
   } else
#endif
   {
   const unsigned at=response_bin/2;
   real=re[at];imag=im[at];
   if(response_bin&1u) {
    real=spectrum_midpoint(real,re[at+1]);
    imag=spectrum_midpoint(imag,im[at+1]);
   }
   }
   uint32_t ar=real<0?0u-(uint32_t)real:(uint32_t)real;
   uint32_t ai=imag<0?0u-(uint32_t)imag:(uint32_t)imag;
   uint32_t peak=ar|ai;int down=peak?17-__builtin_clz(peak):0;if(down<0)down=0;
   hr=real>>down;hi=-(imag>>down);
   uint32_t norm=rsvc_isqrt32((uint32_t)(hr*hr)+(uint32_t)(hi*hi));
   if(norm){hr=hr*32767/(int32_t)norm;hi=hi*32767/(int32_t)norm;}
   else hr=hi=0;
  }
  if(noise) {
   unsigned old_bin=bin;
   /* At 1.5 kHz and above, follow the same harmonic at the prior
    * pitch before falling back to the two-bin neighborhood. */
   if(smooth_phase&&s->previous_half_voiced&&!quiet_bass&&bin>=96u) {
    const uint32_t previous_frequency=prior_wo*(uint32_t)m;
    const unsigned candidate=(previous_frequency+4194304u)>>23;
    const unsigned distance=candidate>bin?candidate-bin:bin-candidate;
    if(candidate<256u&&distance<=5u&&s->noise_bin_epoch[candidate]+1==epoch)
     old_bin=candidate;
   }
   if(old_bin==bin && smooth_phase && s->noise_bin_epoch[bin]+1!=epoch) {
    /* Follow a noise component that moved to a nearby FFT bin during
     * a small pitch change. Prefer the prior bin in the expected direction. */
    const bool rising=wo>=prior_wo;
    for(unsigned distance=1;distance<=2;distance++) {
     const unsigned left=bin>=distance?bin-distance:bin;
     const unsigned right=bin+distance<256?bin+distance:bin;
     const unsigned expected=rising?left:right;
     const unsigned other=rising?right:left;
     if(s->noise_bin_epoch[expected]+1==epoch){old_bin=expected;break;}
     if(s->noise_bin_epoch[other]+1==epoch){old_bin=other;break;}
    }
   }
   const uint32_t phase=advance_noise_phase(s,epoch,bin,old_bin);
   int32_t exr=cosine(phase)>>15,exi=cosine(phase-0x40000000u)>>15;
   r[bin]=rsvc_mul_q15(harmonic,exr);i[bin]=rsvc_mul_q15(harmonic,exi);
   have_noise|=harmonic!=0;
   periodic[m]=(periodic_harmonic){0,0};
   continue;
  }
  /* The LPC filter can rotate a harmonic between adjacent windows even
   * when the excitation stays periodic. Smooth that rotation then restore
   * unit magnitude so the spectral envelope still controls the level. */
  rsvc_harmonic_phase *history=&s->periodic_phase[m];
  if(smooth_phase && history->epoch+1==epoch) {
   const int32_t real=(hr+3*(int32_t)history->real)/4;
   const int32_t imag=(hi+3*(int32_t)history->imag)/4;
   const uint32_t norm=rsvc_isqrt32((uint32_t)(real*real)+(uint32_t)(imag*imag));
   if(norm){hr=real*32767/(int32_t)norm;hi=imag*32767/(int32_t)norm;}
  }
  *history=(rsvc_harmonic_phase){epoch,(int16_t)hr,(int16_t)hi};
  /* Shape the periodic pulse without changing its harmonic amplitudes.
   * Keep this rotation out of the filter-phase history. */
  const int32_t real=lpc12_pulse_phase[m][0],imag=lpc12_pulse_phase[m][1];
  const int32_t rotated=(hr*real-hi*imag)>>15;
  hi=(hr*imag+hi*real)>>15;
  hr=rotated;
  periodic[m]=(periodic_harmonic){rsvc_mul_q15(harmonic,hr),rsvc_mul_q15(harmonic,hi)};
 }
 if(!voiced)have_noise=broadband_noise(s->envelope_power,noise_gain,epoch,r,i);
 /* Advance past the unused random draws so subsequent slices keep their phases. */
 if(!voiced)
  for(int m=L;m<noise_grid_harmonics;m++)(void)random_phase(&s->random);
 if(!have_noise) {
  memset(pcm,0,80*sizeof *pcm);
  memset(pcm+432,0,80*sizeof *pcm);
 }
 else
 rsvc_ifft_window(r,i,pcm);
 if(voiced) {
  /* Reuse the previous voiced trajectory in the overlap. At a voiced
   * onset or a large pitch jump, fade in the destination pitch instead. */
  rsvc_pitch_glide left=s->previous_glide;
#ifdef RSVC1200_KERNELS
  if(pitch_jump||!s->previous_half_voiced)left=(rsvc_pitch_glide){glide.phase-80u*wo,wo,wo};
#else
  /* When the pitch changes sharply, the new harmonics belong to the
   * new pitch throughout the fade. Reading them along the previous
   * trajectory shifts their spectrum and can create a short burst. */
  const bool incompatible_pitch=8u*wo>11u*prior_wo||8u*prior_wo>11u*wo;
  if(pitch_jump||!s->previous_half_voiced||incompatible_pitch)
   left=(rsvc_pitch_glide){glide.phase-80u*wo,wo,wo};
#endif
  s->phase=synthesize_periodic(s,pcm,left,glide,periodic,L,r,i);
 } else s->phase+=clock_wo*80u;
 s->previous_glide=glide;
 const int16_t *boost=epoch>1 && !voiced && !s->previous_half_voiced ?
                       noise_overlap_boost[delay_attack] : NULL;
 s->previous_half_voiced=voiced!=0;
 /* Complementary raised-cosine weights reach each window center with
  * zero slope and unit total gain throughout the overlap. */
 uint32_t peak=pcm[0]<0?0u-(uint32_t)pcm[0]:(uint32_t)pcm[0];
 for(unsigned j=1;j<80;j++) {
  const int32_t rise=rsvc_overlap_rise[j];
#ifdef RSVC1200_KERNELS
  s->overlap[j-1]=s->overlap[79+j]+mul(pcm[432+j],rise,30);
#else
  if(delay_attack) {
   /* The stored waveform already has the falling cosine factor.
    * Keep more of it early in a sharp upward transition. */
   const int32_t old=s->overlap[79+j];
   const int32_t keep=rise/2;
   const int32_t enter=rise-mul(keep,(1<<30)-rise,30);
   s->overlap[j-1]=rsvc_clamp32((int64_t)old+mul(old,keep,30)+mul(pcm[432+j],enter,30));
  } else {
   s->overlap[j-1]=s->overlap[79+j]+mul(pcm[432+j],rise,30);
  }
#endif
  if(boost) {
   const int32_t sample=s->overlap[j-1];
   s->overlap[j-1]=rsvc_clamp32((int64_t)sample+mul(sample,boost[j],15));
  }
  const int32_t sample=s->overlap[j-1];
  const uint32_t magnitude=sample<0?0u-(uint32_t)sample:(uint32_t)sample;
  if(magnitude>peak)peak=magnitude;
  s->overlap[79+j]=mul(pcm[j],(1<<30)-rise,30);
 }
 s->overlap[79]=pcm[0];
#ifdef RSVC1200_KERNELS
 if(peak>30000*256){uint32_t ratio=(30000u*256u)/(peak>>15);uint32_t gain=ratio*ratio>>15;
  for(unsigned j=0;j<80;j++)s->overlap[j]=mul(s->overlap[j],(int32_t)gain,15);
  peak=sample_peak(s->overlap,80);
 }
#else
 /* Compress only peaks above a soft knee. The continuous mapping avoids
  * changing the gain of an entire overlap-add hop for one loud sample. */
 enum { knee_q8 = 27500 * 256, margin_q8 = (32760 - 27500) * 256 };
 if(peak>knee_q8) {
  for(unsigned j=0;j<80;j++) {
   const int32_t sample=s->overlap[j];
   const uint32_t magnitude=sample<0?0u-(uint32_t)sample:(uint32_t)sample;
   if(magnitude<=knee_q8)continue;
   const uint32_t excess=magnitude-knee_q8;
   const int32_t softened=knee_q8+(int32_t)(((uint64_t)excess*margin_q8)/(excess+margin_q8));
   s->overlap[j]=sample<0?-softened:softened;
  }
  peak=sample_peak(s->overlap,80);
 }
#endif
 peak>>=8;
 s->last_pcm_peak=peak>32767u?32767u:peak;
 for(unsigned j=0;j<80;j++)out[j]=q8_to_pcm(s->overlap[j]);
}

RSVC_CORE_INIT void rsvc_init_decoder(rsvc_decoder *s,const int16_t mean[spectral_order])
{
 memset(s,0,sizeof *s);s->random=1;s->mixed_random=1;s->wo=26843546;
 s->previous_glide=(rsvc_pitch_glide){0u-s->wo*80u,s->wo,s->wo};
 for(unsigned j=0;j<spectral_order;j++) {
  s->lsp[j]=(uint32_t)(((uint64_t)j<<31)/(spectral_order+1));
  s->previous_endpoint[j]=mean[j];
 }
}

#ifndef RSVC1200_KERNELS
static uint32_t spectral_turns(int32_t endpoint)
{
 /* Split 2^32 / 64000 so both products fit in uint32_t. */
 const uint32_t frequency=(uint32_t)endpoint;
 return frequency*67108u+(frequency*55296u)/64000u;
}

bool rsvc_synthesize_frame_20ms(rsvc_decoder *s,int16_t *speech,
                                  unsigned wi,unsigned ei,unsigned first,unsigned last,
                                  const int32_t *midpoint, int32_t gain_correction)
{
#if defined(RSVC_RATE) && RSVC_RATE != 3200
 (void)midpoint;
#endif
 const uint32_t pitch=26843546u+(wi*7340032u+2)/5;
 const int32_t energy=rsvc_gain_from_index(ei);
 const uint32_t power=exp2q(energy+noise_power_fraction_bits*65536);
 const uint32_t background=observe_noise_floor(&s->noise_floor,power);
 const uint32_t endpoint_pitch=last?pitch:noise_grid_wo;
 const bool continuous=first&&last&&s->voiced;
 /* Leave the first half at the previous pitch for changes above 11:8.
  * The existing overlap fades to the new pitch without a sweep between
  * two estimates that may belong to different periodic segments. */
 const bool jump=continuous&&(8u*pitch>11u*s->wo||8u*s->wo>11u*pitch);
 const uint32_t voiced_midpoint=jump?s->wo:s->wo/2+pitch/2;
 const uint32_t midpoint_pitch=first?(continuous?voiced_midpoint:pitch):noise_grid_wo;
 const int32_t midpoint_gain=(s->energy+energy)/2+gain_correction;
 /* Four gain steps are approximately 6.25 dB. */
 const bool delay_attack=energy-s->energy>4*34016;
 uint32_t lsp[spectral_order];
 for(unsigned j=0;j<spectral_order;j++)lsp[j]=spectral_turns(s->previous_endpoint[j]);
 for(unsigned half=0;half<2;half++) {
  uint32_t ls[spectral_order];
  int32_t amp[81];
  int32_t *re=s->envelope_re,*im=s->envelope_im;
  uint32_t wo=half?endpoint_pitch:midpoint_pitch;
  const uint32_t start=half?(first&&last&&!jump?midpoint_pitch:wo):(continuous&&!jump?s->wo:wo);
  const unsigned mask=half?last:first;
  if(mask&1u) {
   s->last_low_voiced_wo=wo;
   s->noise_grid_halves_left=noise_grid_hold_halves;
  } else if(s->noise_grid_halves_left) {
   --s->noise_grid_halves_left;
   if(!mask) {
    const uint32_t last_voiced=s->last_low_voiced_wo;
    const uint32_t difference=pitch>last_voiced?pitch-last_voiced:last_voiced-pitch;
    wo=difference<=last_voiced/5?pitch:last_voiced;
   }
  }
  unsigned L=0x80000000u/wo;
  if(L>80)L=80;
  if(half)
   memcpy(ls,lsp,sizeof ls);
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
  else if(midpoint)
   for(unsigned j=0;j<spectral_order;j++)ls[j]=spectral_turns(midpoint[j]);
#endif
  else if(decoder_is_3200(s))
   for(unsigned j=0;j<spectral_order;j++)ls[j]=s->lsp[j]/2+lsp[j]/2;
  else {
   /* Favor the established spectrum during an attack and the new one
    * during a release so the midpoint follows the coded level change. */
   const int32_t numerator=rsvc_2400_midpoint_numerator(energy-s->energy);
   for(unsigned j=0;j<spectral_order;j++) {
    const int32_t delta=(int32_t)(lsp[j]-s->lsp[j]);
    ls[j]=s->lsp[j]+(uint32_t)((delta/16)*numerator);
   }
  }
  /* Sample the envelope near the middle of the glide. The oscillator
   * still uses the transmitted pitch at the end of the hop. */
  uint32_t sample_pitch=wo;
  if((mask&1u)&&s->previous_half_voiced&&!jump) {
   const int32_t change=(int32_t)start-(int32_t)wo;
   const int32_t bound=(int32_t)(wo/5);
   if(change> -bound&&change<bound)
    sample_pitch=(uint32_t)((int32_t)wo+change*4/8);
  }
  const bool mode3200=decoder_is_3200(s);
  const uint32_t analysis_pitch=mask?(mode3200?wo:sample_pitch):noise_grid_wo;
  const int analysis_count=mask?(int)L:noise_grid_harmonics;
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
  int32_t glide_amp[81];
  int32_t *periodic_amp=mode3200&&sample_pitch!=wo?glide_amp:NULL;
#endif
  const int32_t noise_gain=amplitudes(s,ls,analysis_pitch,analysis_count,half?energy:midpoint_gain,
                                      re,im,amp,background
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
                                      ,sample_pitch,periodic_amp
#endif
                                      );
  /* Fade in the first aperiodic component over one FFT bin (15.625 Hz)
   * below the 150 Hz cutoff. A hard switch can cause a bass level step. */
  enum { first_noise_cutoff=80530637u, first_noise_fade=1u<<23 };
  if(!(mask&1u)&&analysis_pitch<first_noise_cutoff) {
   const uint32_t fade_start=first_noise_cutoff-first_noise_fade;
   int32_t weight=first_noise_floor;
   if(analysis_pitch>fade_start) {
    const int32_t position=(int32_t)((analysis_pitch-fade_start)>>8);
    weight+=(position*((1<<15)-first_noise_floor))>>15;
   }
   amp[1]=mul(amp[1],weight,15);
  }
  /* A lone voiced half starts at its coded pitch. On a drop beyond 5:4,
   * fading in on the faster trajectory shifts the harmonics up. */
  const bool release_jump=!half && (first&1u) && !last && s->voiced && 4u*s->wo>5u*wo;
  synthesize(s,speech+half*80,start,wo,L,mask,(half&&jump)||release_jump,delay_attack,amp,re,im,
             noise_gain
#if !defined(RSVC1200_KERNELS) && (!defined(RSVC_RATE) || RSVC_RATE == 2400)
             ,analysis_pitch
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
             ,periodic_amp
#endif
             );
 }
 s->wo=endpoint_pitch;s->voiced=last!=0;s->energy=energy;memcpy(s->lsp,lsp,sizeof lsp);
 return (first|last)!=0;
}
#endif

static int32_t shift32(int32_t x,int down) {
 return down>=0?x>>down:(int32_t)((uint32_t)x<<-down);
}
static int16_t filter_encoder_input(rsvc_encoder *s,int16_t input)
{
 /* Fourth-order Chebyshev II at 8 kHz, with a 60 Hz stopband edge and
  * 30 dB rejection. Low-Q section first, with unity gain at Nyquist. */
 static const struct {int32_t b0,b1,feedback1,feedback2;} sections[2]={
  {1018233902,-2036136571,2034418313,-964444238},
  {1049533698,-2097078261,2095307880,-1027095952},
 };
 /* Keep eight fractional bits in the history. Bound it to eight times
  * full scale so the two sections' signed 64-bit sums cannot overflow. */
 enum { history_limit = 1<<26 };
 int32_t sample=(int32_t)input*256;
 for(unsigned i=0;i<2;i++) {
  rsvc_highpass_section *history=&s->input_highpass[i];
  const int64_t sum=rsvc_mul_wide(sections[i].b0,sample+history->x2)+
                    rsvc_mul_wide(sections[i].b1,history->x1)+
                    rsvc_mul_wide(sections[i].feedback1,history->y1)+
                    rsvc_mul_wide(sections[i].feedback2,history->y2);
  int32_t output=(int32_t)((sum+(INT64_C(1)<<29))>>30);
  if(output>history_limit)output=history_limit;
  if(output< -history_limit)output=-history_limit;
  history->x2=history->x1;
  history->x1=sample;
  history->y2=history->y1;
  history->y1=output;
  sample=output;
 }
 return q8_to_pcm(sample);
}

static void nlp_advance(rsvc_encoder *s,const int16_t speech[80]) {
 rsvc_pitch_advance(&s->pitch,speech);
 /* Clean the LPC and gain input. Keep the original pitch signal to avoid
  * interpreting the steep filter's decaying response as a lower pitch. */
 memmove(s->filtered_speech,s->filtered_speech+80,240*sizeof *s->filtered_speech);
 for(unsigned i=240;i<320;i++)
  s->filtered_speech[i]=filter_encoder_input(s,s->pitch.speech[i]);
}

static int32_t chebyshev(const int32_t *q,int32_t x,unsigned half) {
 int32_t b1=0,b2=0;
 for(unsigned j=0;j<half;j++){int32_t b=(int32_t)((uint32_t)q[j]+m17_smul_shift(x,b1,29)-(uint32_t)b2);b2=b1;b1=b;}
 return (int32_t)((uint32_t)q[half]+m17_smul_shift(x,b1,30)-(uint32_t)b2);
}
#ifndef RSVC1200_KERNELS
/* Lower cosine-table indices for uniform buckets across Q30 [-1, 1]. */
static const uint16_t lsf_angle_buckets[257]={
 2047, 1966, 1932, 1906, 1884, 1865, 1847, 1831, 1816, 1802, 1788, 1775, 1763, 1751, 1740, 1729,
 1718, 1708, 1698, 1688, 1678, 1669, 1660, 1651, 1642, 1633, 1625, 1616, 1608, 1600, 1592, 1584,
 1576, 1569, 1561, 1554, 1546, 1539, 1532, 1525, 1518, 1511, 1504, 1497, 1490, 1483, 1477, 1470,
 1464, 1457, 1451, 1444, 1438, 1432, 1425, 1419, 1413, 1407, 1401, 1395, 1389, 1383, 1377, 1371,
 1365, 1359, 1353, 1347, 1342, 1336, 1330, 1324, 1319, 1313, 1307, 1302, 1296, 1291, 1285, 1280,
 1274, 1269, 1263, 1258, 1252, 1247, 1241, 1236, 1231, 1225, 1220, 1215, 1209, 1204, 1199, 1193,
 1188, 1183, 1178, 1172, 1167, 1162, 1157, 1152, 1146, 1141, 1136, 1131, 1126, 1121, 1115, 1110,
 1105, 1100, 1095, 1090, 1085, 1080, 1074, 1069, 1064, 1059, 1054, 1049, 1044, 1039, 1034, 1029,
 1024, 1018, 1013, 1008, 1003, 998, 993, 988, 983, 978, 973, 967, 962, 957, 952, 947,
 942, 937, 932, 926, 921, 916, 911, 906, 901, 895, 890, 885, 880, 875, 869, 864,
 859, 854, 848, 843, 838, 832, 827, 822, 816, 811, 806, 800, 795, 789, 784, 778,
 773, 767, 762, 756, 751, 745, 740, 734, 728, 723, 717, 711, 705, 700, 694, 688,
 682, 676, 670, 664, 658, 652, 646, 640, 634, 628, 622, 615, 609, 603, 596, 590,
 583, 577, 570, 564, 557, 550, 543, 536, 529, 522, 515, 508, 501, 493, 486, 478,
 471, 463, 455, 447, 439, 431, 422, 414, 405, 396, 387, 378, 369, 359, 349, 339,
 329, 318, 307, 296, 284, 272, 259, 245, 231, 216, 200, 182, 163, 141, 115, 81,
 0,
};
#endif

static uint32_t acos_turn(int32_t x)
{
 unsigned lo = 0, hi = 2048;
#ifndef RSVC1200_KERNELS
 const unsigned bucket = ((uint32_t)x + (1u << 30)) >> 23;
 if (bucket < 256u) {
  lo = lsf_angle_buckets[bucket + 1];
  hi = (unsigned)lsf_angle_buckets[bucket] + 1;
 }
#endif
 while (lo + 1 < hi) {
  const unsigned mid = (lo + hi) / 2;
  if (c2_cos[mid] >= x) lo = mid;
  else hi = mid;
 }
 const uint32_t step = (uint32_t)(c2_cos[lo] - c2_cos[hi]);
 const int32_t distance = c2_cos[lo] - x;
#ifndef RSVC1200_KERNELS
 if (step && (uint32_t)distance <= step) {
  /* A cosine-table step fits in 21 bits. Compute the Q20 quotient
   * in two groups so both dividends fit in 32 bits. */
  const uint32_t dividend = (uint32_t)distance << 11;
  const uint32_t high = dividend / step;
  const uint32_t remainder = dividend - high * step;
  const uint32_t fraction = (high << 9) + ((remainder << 9) / step);
  return (lo << 20) + fraction;
 }
#endif
 uint32_t fraction = step ? (uint32_t)(((uint64_t)distance << 20) / step) : 0;
 if (fraction > (1u << 20)) fraction = 1u << 20;
 return (lo << 20) + fraction;
}
static unsigned lpc_lsps(const int32_t *ak,uint32_t *lsps,unsigned order) {
 const unsigned half=order/2;
 int32_t p[spectral_order/2+1],q[spectral_order/2+1];p[0]=q[0]=1<<22;
 for(unsigned i=1;i<=half;i++){
  p[i]=rsvc_clamp32((int64_t)ak[i]+ak[order+1-i]-p[i-1]);
  q[i]=rsvc_clamp32((int64_t)ak[i]-ak[order+1-i]+q[i-1]);
 }
 for(unsigned i=0;i<half;i++){p[i]=rsvc_clamp32(2ll*p[i]);q[i]=rsvc_clamp32(2ll*q[i]);}
 for(unsigned which=0;which<2;which++) {
  int32_t *a=which?q:p;uint32_t peak=1;
  for(unsigned i=0;i<=half;i++){uint32_t v=a[i]<0?0u-(uint32_t)a[i]:(uint32_t)a[i];peak|=v;}
  int down=7-__builtin_clz(peak);
  for(unsigned i=0;i<=half;i++)a[i]=shift32(a[i],down);
 }
 int32_t xl=1<<30;unsigned roots=0;
 for(unsigned j=0;j<order;j++) {
  const int32_t *a=(j&1)?q:p;int32_t left=chebyshev(a,xl,half),xr=xl;
  while(xr>=-(1<<30)) {
   xr=xl-10737418;int32_t right=chebyshev(a,xr,half);
   if((right<=0&&left>=0)||(right>=0&&left<=0)) {
    int32_t xm=0;
    for(unsigned n=0;n<6;n++){xm=xl/2+xr/2;int32_t mid=chebyshev(a,xm,half);
     if((mid^left)>=0&&mid&&left){xl=xm;left=mid;}else xr=xm;}
    lsps[j]=acos_turn(xm);xl=xm;roots++;break;
   }
   left=right;xl=xr;
  }
 }
 return roots;
}
/* The LPC normalization bounds four squared samples to int32_t. */
static inline int64_t segment_power(const int16_t *samples,unsigned count)
{
 int64_t result=0;
 unsigned j=0;
 for(;j+4<=count;j+=4) {
  const int32_t a=samples[j],b=samples[j+1],c=samples[j+2],d=samples[j+3];
  result+=a*a+b*b+c*c+d*d;
 }
 for(;j<count;j++)result+=(int32_t)samples[j]*samples[j];
 return result;
}
/* Keep one copy in flash outside the SRAM-resident encoder. */
#if defined(__csky__)
__attribute__((noinline,noclone,optimize("O2")))
#endif
static unsigned lpc_analyze(const int32_t windowed[320],uint32_t lsps[spectral_order],
                            const int32_t bandwidth[spectral_order+1],int32_t *gain
#ifdef RSVC1200_KERNELS
                            ,int32_t *analyzed_gain
#else
                            ,int32_t *log_gain
#endif
                            ) {
 uint32_t peak=1;
 for(unsigned i=21;i<300;i++){uint32_t a=windowed[i]<0?0u-(uint32_t)windowed[i]:(uint32_t)windowed[i];peak|=a;}
 int down=18-__builtin_clz(peak);int16_t samples[279];
 for(unsigned i=0;i<279;i++)samples[i]=(int16_t)shift32(windowed[21+i],down);
 int32_t r[spectral_order+1],a[spectral_order+1]={1<<22};
 const bool gain_only=lsps==NULL;
 const unsigned order=gain_only?10:spectral_order;
 /* Pair adjacent lags so each four-sample block shares the left samples
  * and three of the right samples. Four signed products fit in 32 bits. */
 enum { short_window_samples=120, short_window_start=(279-short_window_samples)/2,
        short_window_end=short_window_start+short_window_samples };
 /* The full and centered power use the same normalized samples. */
 const int64_t center_power=segment_power(samples+short_window_start,short_window_samples);
 const int64_t power=segment_power(samples,short_window_start)+center_power+
                     segment_power(samples+short_window_end,279-short_window_end);
 r[0]=(int32_t)(power>>6);
 for(unsigned lag=1;lag<order;lag+=2) {
  const unsigned count=278-lag;
  int64_t first=0,second=0;
  unsigned i=0;
  for(;i+4<=count;i+=4) {
   const int32_t a0=samples[i],a1=samples[i+1],a2=samples[i+2],a3=samples[i+3];
   const int16_t *b=samples+i+lag;
   const int32_t b1=b[1],b2=b[2],b3=b[3];
   first+=a0*b[0]+a1*b1+a2*b2+a3*b3;
   second+=a0*b1+a1*b2+a2*b3+a3*b[4];
  }
  for(;i<count;i++) {
   first+=(int32_t)samples[i]*samples[i+lag];
   second+=(int32_t)samples[i]*samples[i+lag+1];
  }
  first+=(int32_t)samples[count]*samples[278];
  r[lag]=(int32_t)(first>>6);
  r[lag+1]=(int32_t)(second>>6);
 }
 int rs=r[0]>0?9-__builtin_clz((uint32_t)r[0]):0;if(rs<0)rs=0;
 for(unsigned i=0;i<=order;i++)r[i]>>=rs;
 int32_t energy=r[0];
 int64_t residual=r[0];
 for(unsigned stage=1;stage<=order&&energy>0;stage++) {
  int64_t sum=r[stage];
  for(unsigned j=1;j<stage;j++)sum+=mul(a[j],r[stage-j],22);
  int32_t k=0;
  if(sum<=energy&&sum>=-energy)k=(int32_t)(-sum*(1<<30)/energy);
  a[stage]=k>>8;
  /* Update mirrored taps together while both old coefficients are live. */
  for(unsigned j=1;j<=stage/2;j++) {
   const unsigned mirror=stage-j;
   const int32_t left=a[j],right=a[mirror];
   a[j]=rsvc_clamp32((int64_t)left+mul(k,right,30));
   if(j!=mirror)a[mirror]=rsvc_clamp32((int64_t)right+mul(k,left,30));
  }
  energy=mul(energy,(1<<30)-mul(k,k,30),30);
  if(stage==10 || (stage<10 && energy<=0)) {
   /* The wire energy still uses the order-ten residual. Capture it before
    * the last two Levinson steps change the predictor. */
   residual=0;
   for(unsigned j=0;j<=stage;j++)residual+=mul(a[j],r[j],22);
  }
 }
 if(residual<1)residual=1;
 int32_t elog=log2q((uint32_t)residual)+(2*down-10+rs)*65536;
 /* Center the 15 ms gain window within the longer formant window.
  * Normalize by their squared window weights and cap the correction at 6 dB. */
 enum { short_window_normalization_q16=13342,max_gain_correction_q16=130624 };
 const uint32_t short_power=(uint32_t)(center_power>>(6+rs));
 if(short_power && r[0]>0) {
  int32_t correction=log2q(short_power)-log2q((uint32_t)r[0])+short_window_normalization_q16;
  if(correction>max_gain_correction_q16)correction=max_gain_correction_q16;
  if(correction< -max_gain_correction_q16)correction=-max_gain_correction_q16;
  elog+=correction;
 }
 if(gain_only) {
  *gain=elog;
  return 0;
 }
#ifdef RSVC1200_KERNELS
 *analyzed_gain=elog;
#else
 if(log_gain)*log_gain=elog;
#endif
 for(unsigned j=0;j<=spectral_order;j++)a[j]=mul(a[j],bandwidth[j],30);
 if(lpc_lsps(a,lsps,spectral_order)!=spectral_order)
  for(unsigned j=0;j<spectral_order;j++)lsps[j]=(uint32_t)(((uint64_t)j<<31)/spectral_order);
 enum { energy_levels=32 };
 int index=((elog-gain_headroom_q16+217706)*energy_levels+544264)/1088529;
#ifndef RSVC1200_KERNELS
 if(index<3) {
  for(unsigned j=0;j<3;j++) {
   const int32_t split=(rsvc_gain_from_index(j)+rsvc_gain_from_index(j+1))/2;
   if(elog<=split)return j;
  }
  return 3;
 }
#endif
 return index<0?0:index>=energy_levels?energy_levels-1:(unsigned)index;
}
RSVC_CORE_INIT void rsvc_init_encoder(rsvc_encoder *s,const int16_t mean[spectral_order])
{
 rsvc_pitch_init(&s->pitch);
 /* The pitch tracker clears the first member. Clear the following LPC state. */
 memset((unsigned char *)s+sizeof s->pitch,0,sizeof *s-sizeof s->pitch);
 for(unsigned j=0;j<spectral_order;j++)
  s->previous_endpoint[j]=mean[j];
}
static void spectral_weights(const uint32_t power[257], const int32_t target[spectral_order],
                             uint8_t weights[spectral_order])
{
 uint32_t local[spectral_order],peak=1;
 for(unsigned j=0;j<spectral_order;j++) {
  const unsigned bin=((unsigned)target[j]*512u+32000u)/64000u;
  const unsigned first=bin>4?bin-4:0;
  const unsigned last=bin+4<256?bin+4:256;
  uint32_t energy=0;
  for(unsigned k=first;k<=last;k++)energy+=power[k]>>5;
  local[j]=energy;
  if(energy>peak)peak=energy;
 }
 for(unsigned j=0;j<spectral_order;j++) {
  const int32_t left=j?target[j]-target[j-1]:target[j];
  const int32_t right=j+1<spectral_order?target[j+1]-target[j]:32000-target[j];
  /* Closely spaced roots describe narrow formants. Give those roots
   * and strong spectral regions finer placement in the residual search. */
  weights[j]=(left<180*8 || right<180*8)+(local[j]>peak/4);
 }
}

#ifndef RSVC1200_KERNELS
static void lsp_to_spectral_vector(const uint32_t lsps[spectral_order],int32_t target[spectral_order])
{
 for(unsigned j=0;j<spectral_order;j++) {
  uint32_t low;
  const uint32_t high=m17_product_hi(lsps[j],64000u,&low);
  target[j]=(int32_t)(high+(low>>31));
 }
}

M17_TX_HOT void rsvc_analyze_frame_20ms(rsvc_encoder *s,const int16_t *speech,
                                         rsvc_frame_parameters *frame,int32_t target[spectral_order],
                                         int16_t *midpoint_prefix)
{
 uint32_t lsps[spectral_order];
 rsvc_pitch_state *pitch=&s->pitch;
 nlp_advance(s,speech);
 unsigned prior=s->previous_low_voice?pitch->previous_voiced_period:0;
 const rsvc_pitch_estimate first_pitch=rsvc_pitch_analyze(pitch,RSVC_PITCH_AT_LPC_HOP);
 const unsigned first_period=first_pitch.period_q8;
 const unsigned first=first_pitch.voicing?rsvc_pitch_band_mask(pitch,first_period,false,prior):0;
 /* Advancing by 80 samples drops the start of the midpoint window. */
 if(midpoint_prefix)memcpy(midpoint_prefix,s->filtered_speech+21,midpoint_prefix_samples*sizeof *midpoint_prefix);
 nlp_advance(s,speech+80);
 prior=(first&1u)?pitch->previous_voiced_period:0;
 const rsvc_pitch_estimate last_pitch=rsvc_pitch_analyze(pitch,RSVC_PITCH_AT_LPC_HOP);
 unsigned period=last_pitch.period_q8;
 const unsigned last_mask=last_pitch.voicing?rsvc_pitch_band_mask(pitch,period,false,prior):0;
 s->previous_low_voice=(last_mask&1u)!=0;
 /* Preserve the pitch estimate in packets with two unvoiced halves. */
 if(!last_mask && first)period=first_period;
 else if(first&last_mask&1u) {
  /* Compensate for the remaining lag in the smoothed period estimates. */
  const int movement=(int)period-(int)first_period;
  const int limit=(int)(period/8);
  /* Extrapolate only when the latest pitch estimate supports the motion. */
  if(movement> -limit && movement<limit && pitch->pitch_tolerance_q16<1100)
   period=(unsigned)((int)period+movement/8);
 }
 uint32_t wo=(uint32_t)(((uint64_t)1<<40)/period);
 int wi=((int32_t)wo-26843546+734003)/1468006;if(wi<0)wi=0;if(wi>127)wi=127;
 /* Gain and formants keep their own analysis window. */
 for(unsigned j=21;j<300;j++)s->windowed[j]=((int32_t)s->filtered_speech[j]*c2_window[j])>>15;
 /* Preserve more formant definition around transitions. Keep extra
  * widening when both halves sustain a periodic low band. */
 const int32_t *bandwidth=clean_lpc_bandwidth[(first&last_mask&1u)!=0];
 const unsigned ei=lpc_analyze(s->windowed,lsps,bandwidth,NULL,NULL);
 lsp_to_spectral_vector(lsps,target);
 frame->pitch=(unsigned)wi;
 frame->gain=ei;
 frame->first_mask=first;
 frame->last_mask=last_mask;
 frame->valid_lsp=lsps[0]!=0;
 spectral_weights(pitch->power,target,frame->weights);
}

static void prepare_midpoint_window(rsvc_encoder *s,const int16_t midpoint_prefix[midpoint_prefix_samples])
{
 for(unsigned j=21;j<80;j++)s->windowed[j]=((int32_t)midpoint_prefix[j-21]*c2_window[j])>>15;
 for(unsigned j=80;j<300;j++)s->windowed[j]=((int32_t)s->filtered_speech[j-80]*c2_window[j])>>15;
}


#if !defined(RSVC_RATE) || RSVC_RATE == 3200 || RSVC_RATE == 2400
bool rsvc_analyze_midpoint_envelope(rsvc_encoder *s,const int16_t midpoint_prefix[midpoint_prefix_samples],
                                    const rsvc_frame_parameters *frame,int32_t target[spectral_order],
                                    uint8_t weights[spectral_order], int32_t *log_gain)
{
 prepare_midpoint_window(s,midpoint_prefix);
 uint32_t lsps[spectral_order];
 const int32_t *bandwidth=clean_lpc_bandwidth[(frame->first_mask&frame->last_mask&1u)!=0];
 lpc_analyze(s->windowed,lsps,bandwidth,NULL,log_gain);
 if(!lsps[0])return false;
 lsp_to_spectral_vector(lsps,target);
 spectral_weights(s->pitch.power,target,weights);
 return true;
}
#endif
#endif
