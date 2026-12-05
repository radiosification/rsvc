/* SPDX-License-Identifier: GPL-3.0-only */
/* Derived from the DM-32 M17 fixed-point codec, M17 Project's Codec2-mod,
 * and Codec2 by David Rowe VK5DGR and contributors. GNU GPL version 3
 * applies to the incorporated LGPL 2.1 code under section 3 of that license.
 *
 * RSVC changes recorded 2026-12-05 include fixed-point analysis and synthesis
 * updates for the 2400 bit/s codec.
 *
 * LSP/pitch use turns in Q32, LPC coefficients Q22, amplitudes/PCM Q8,
 * unit phasors Q15 and log2 powers Q16. Envelope powers share a per-frame
 * scale to preserve formant peaks without per-operation soft floats. */
#include "codec_core.h"
#include "fixed_codec.h"
#include <fixed_tables.h>
#include "wide_math.h"
#include "nlp_filter.h"
#include <string.h>
#include <limits.h>
#include <stdbool.h>

#include "noise_suppression.h"

enum { synthesis_q = 20, postfilter_divisor = 5, noise_grid_hold_halves = 2 };
enum { noise_grid_wo = 26843546u, noise_grid_harmonics = 0x80000000u / noise_grid_wo };


/* Q30 powers of 0.998 and 0.996 for LPC bandwidth expansion. */
static const int32_t clean_lpc_bandwidth[2][spectral_order+1]={
 {1073741824,1071594340,1069451152,1067312249,1065177625,1063047270,
  1060921175,1058799333,1056681734,1054568371,1052459234,1050354315,1048253607},
 {1073741824,1069446857,1065169069,1060908393,1056664759,1052438100,
  1048228348,1044035435,1039859293,1035699856,1031557056,1027430828,1023321105}
};

static int32_t clamp32(int64_t x);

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
static uint32_t root(uint32_t x) {
 if(!x)return 0;
 const unsigned bits=32-__builtin_clz(x);
 uint32_t y=1u<<((bits+1)/2);
 if(bits>=6) {
  /* Round sqrt((mantissa+1)*256) up to seed Newton above the root.
   * Dropping an even number of bits keeps the rescale a whole shift. */
  static const uint8_t upper_root[]={
   66,68,70,72,74,76,77,79,80,82,84,85,
   87,88,90,91,92,94,95,96,98,99,100,102,
   103,104,105,107,108,109,110,111,112,114,115,116,
   117,118,119,120,121,122,123,124,125,126,127,128,
  };
  const unsigned shift=(bits-5)/2;
  const unsigned mantissa=x>>(2*shift);
  y=((upper_root[mantissa-16]<<shift)+15u)>>4;
 }
 for(;;){uint32_t z=(y+x/y)/2;if(z>=y)return y;y=z;}
}
static uint32_t random_phase(rsvc_decoder *s) {
 s->random=s->random*1103515245u+12345u;
 unsigned r=(s->random>>16)&32767;
 return r*131076u; /* 2^32/32767, rounded; same Codec2 PRNG sequence. */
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

static void spectrum(const int32_t ak[spectral_order+1],int32_t re[129],int32_t im[129],int32_t power[256]) {
 uint32_t peak=1;int32_t q[spectral_order+1];
 for(unsigned j=0;j<=spectral_order;j++){uint32_t a=ak[j]<0?0u-(uint32_t)ak[j]:(uint32_t)ak[j];if(a>peak)peak=a;}
 int shift=8-__builtin_clz(peak); /* largest coefficient in [2^23,2^24). */
 for(unsigned j=0;j<=spectral_order;j++)q[j]=shift>=0?ak[j]>>shift:(int32_t)((uint32_t)ak[j]<<-shift);
 /* Keep only the evaluated bins. Synthesis interpolates a complex
  * response at an odd bin if a harmonic actually uses it. */
 const unsigned bins=re?257:256;
 for(unsigned k=0;k<bins;k+=2) {
  int32_t r,i;rsvc_lpc_response(q,k,&r,&i);
  if(k<256){
   uint32_t a=r<0?0u-(uint32_t)r:(uint32_t)r,b=i<0?0u-(uint32_t)i:(uint32_t)i;
   uint32_t max=a>b?a:b;int down=max?17-__builtin_clz(max):0;if(down<0)down=0;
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

static void sample_envelope(const int32_t power[257],uint32_t wo,int L,int32_t gain,int32_t amp[81])
{
 /* Adjacent harmonics share an edge. Subtracting cumulative power at
  * the two edges retains the separate rounding of their fractions. */
 uint32_t edge=(wo>>1)+4194304u;
 uint32_t previous=envelope_at_edge(power,edge);
 for(int m=1;m<=L;m++) {
  edge+=wo;
  const uint32_t next=envelope_at_edge(power,edge);
  const uint32_t sum=next-previous;
  previous=next;
  amp[m]=sum?(int32_t)exp2q((log2q(sum)+gain)/2+8*65536):0;
  if(amp[m]>33554431)amp[m]=33554431;
 }
}

static int32_t scale_tilt_tap(int32_t tap,int32_t correction,int32_t reciprocal,unsigned shift)
{
 /* The normalized reciprocal represents a factor of at least one, so
  * an overflowing difference already saturates the scaled result. */
 int32_t difference;
 if(__builtin_sub_overflow(tap,correction,&difference))return tap<0?INT32_MIN:INT32_MAX;
 return clamp32(rsvc_mul_wide(difference,reciprocal)>>shift);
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

static int32_t spectral_envelope(rsvc_decoder *s,int32_t ak[spectral_order+1],
                                 int32_t re[129],int32_t im[129])
{
 int32_t *pw=s->envelope_power;
 int32_t ag[spectral_order+1],a[256];
 for(unsigned j=0;j<=spectral_order;j++)ag[j]=ak[j]>>j;
 spectrum(ak,re,im,a);spectrum(ag,0,0,pw);
 /* Apply tilt before normalizing power and sampling the harmonics. */
 const int32_t tilt=-spectral_tilt(ak)/3;
 int32_t maxinv=INT32_MIN,maxpw=INT32_MIN;
 for(unsigned k=0;k<256;k+=2) {
  const int32_t inverse=-a[k];
  pw[k]=inverse+(pw[k]-a[k])/postfilter_divisor;
  pw[k]+=(int32_t)k*tilt/512;
  a[k]=inverse;
  if(inverse>maxinv)maxinv=inverse;
  if(pw[k]>maxpw)maxpw=pw[k];
 }
 uint32_t before=0,after=0;
 for(unsigned k=0;k<256;k+=2) {
  before+=2*exp2q(a[k]-maxinv+20*65536);
  const uint32_t power=exp2q(pw[k]-maxpw+20*65536);
  s->envelope_even_power[k/2]=(int32_t)power;
  after+=2*power;
 }
 return log2q(before)-log2q(after)+maxinv-20*65536;
}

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

static void amplitudes(rsvc_decoder *s,const uint32_t lsp[spectral_order],uint32_t wo,int L,int32_t energy,
                       int32_t re[129],int32_t im[129],int32_t amp[81],int32_t *noise_amp,
                       uint32_t background_power_q12)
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
 const int32_t remove=noise_subtraction(background_power_q12,gain);
 /* A new gain or noise estimate can change attenuation even when the
  * quantized LSPs and their unattenuated spectrum match the last hop. */
 if(!same || remove!=s->envelope_remove) {
  cumulative_envelope(s,remove);
  s->envelope_remove=remove;
 }
 sample_envelope(pw,wo,L,gain,amp);
 if(noise_amp) {
  sample_envelope(pw,noise_grid_wo,noise_grid_harmonics,gain,noise_amp);
  noise_amp[1]=mul(noise_amp[1],1049,15);
 }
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

static uint32_t add_periodic(int32_t pcm[80],rsvc_pitch_glide glide,const int32_t cycle[512],int32_t mean) {
 /* Integrate a linear pitch ramp at sample midpoints. Keep 16 fractional
  * bits below the Q32 phase increment for the duration of the ramp. */
 int64_t rate=((int64_t)glide.end-glide.start)*65536/80;
 int64_t pitch=(int64_t)glide.start*65536+rate/2;
 uint64_t phase=(uint64_t)glide.phase<<16;
 for(unsigned j=0;j<80;j++) {
  uint32_t position=(uint32_t)(phase>>16);
  unsigned index=position>>23,frac=(position>>8)&32767u;
  int32_t a=cycle[index],b=cycle[(index+1)&511u];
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

static uint32_t synthesize_periodic(int32_t pcm[512],rsvc_pitch_glide left,rsvc_pitch_glide right,
                                    const periodic_harmonic harmonics[81],int count,
                                    int32_t r[257],int32_t i[257]) {
 /* One IFFT in harmonic-number space produces a single cycle. Read it
  * at the same pitch trajectory in both overlapping synthesis windows. */
 int32_t cycle[512];
 uint32_t max_wo=left.start>left.end?left.start:left.end;
 if(right.start>max_wo)max_wo=right.start;
 if(right.end>max_wo)max_wo=right.end;
 r[0]=i[0]=0;
 unsigned last=0;
 uint32_t harmonic_wo=max_wo;
 for(int m=1;m<=count && harmonic_wo<0x80000000u;m++,harmonic_wo+=max_wo) {
  last=(unsigned)m;
  r[m]=harmonics[m].re;
  i[m]=harmonics[m].im;
  /* Bandlimit for the fastest part of the glide. Taper the top 500 Hz
   * to avoid abrupt harmonic dropouts at Nyquist. */
  if(harmonic_wo>0x70000000u) {
   int32_t weight=(int32_t)((0x80000000u-harmonic_wo)>>13);
   r[m]=rsvc_mul_q15(r[m],weight);
   i[m]=rsvc_mul_q15(i[m],weight);
  }
 }
 rsvc_ifft_harmonics(r,i,cycle,last);
 int64_t sum=0;
 for(unsigned j=0;j<512;j+=2) {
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
 int32_t mean=(int32_t)(sum/512);
 add_periodic(pcm+432,left,cycle,mean);
 return add_periodic(pcm,right,cycle,mean);
}

enum { voicing_bands = 5 };

/* Frequency in Q32 turns per sample at 8 kHz. */
static unsigned voicing_band(uint32_t frequency)
{
 unsigned band=(frequency>=(1u<<29))+(frequency>=(1u<<30)); /* 1 and 2 kHz */
 band+=(frequency>=(1u<<28))+(frequency>=(3u<<29)); /* 500 Hz and 3 kHz */
 return band;
}

static void synthesize(rsvc_decoder *s,int16_t *out,uint32_t start,uint32_t wo,int L,unsigned mask,
                       bool pitch_jump,bool delay_attack,const int32_t amp[81],const int32_t re[129],const int32_t im[129],
                       const int32_t *noise_amp) {
 int32_t r[257]={0},i[257]={0},pcm[512];
 periodic_harmonic periodic[81];
 /* Grid changes affect noise synthesis only. Keep background tracking
  * and the phase clock on the regular grid through the unvoiced gap. */
 const int32_t *background_amp=noise_amp?noise_amp:amp;
 const int background_count=noise_amp?noise_grid_harmonics:L;
 const uint32_t clock_wo=noise_amp?noise_grid_wo:wo;
 uint32_t energy=1,maximum=1;
 for(int m=1;m<=background_count;m++)
  if((uint32_t)background_amp[m]>maximum)maximum=(uint32_t)background_amp[m];
 int eshift=19-__builtin_clz(maximum);if(eshift<0)eshift=0;
 for(int m=1;m<=background_count;m++){uint32_t a=(uint32_t)background_amp[m]>>eshift;energy+=a*a;}
 /* Store the background estimate in log2 amplitude, Q16. */
 int32_t level=(log2q(energy)-log2q((uint32_t)background_count))/2+(eshift-8)*65536;
 if(!mask && level<435412)s->bg+=(level-s->bg)/10; /* 40 dB power */
 uint32_t threshold=exp2q(s->bg+65312+8*65536); /* +6 dB amplitude */
 const bool voiced = mask != 0;
 const uint32_t epoch=++s->synthesis_epoch;
 const uint32_t prior_wo=s->previous_glide.end;
 const uint32_t pitch_change=prior_wo>wo?prior_wo-wo:wo-prior_wo;
 const bool smooth_phase=epoch>1 && !pitch_jump && pitch_change<wo/8;
 rsvc_pitch_glide glide={s->phase,start,clock_wo};
 bool have_noise=false;
 uint32_t frequency=0;
 for(int m=1;m<=L;m++) {
  frequency+=wo;
  unsigned bin=(frequency+4194304u)>>23;
  if(bin>=256)bin=255;
  int32_t harmonic=amp[m];
  const unsigned band = voicing_band(frequency);
  const bool periodic_band = (mask & (1u << band)) != 0;
  const bool noise=!periodic_band || (uint32_t)harmonic<threshold;
  int32_t hr=0,hi=0;
  /* A noise band inside a voiced half uses random phase directly. */
  if(!voiced || !noise)
  {
   const unsigned at=bin/2;
   int32_t real=re[at],imag=im[at];
   if(bin&1u) {
    real=spectrum_midpoint(real,re[at+1]);
    imag=spectrum_midpoint(imag,im[at+1]);
   }
   uint32_t ar=real<0?0u-(uint32_t)real:(uint32_t)real;
   uint32_t ai=imag<0?0u-(uint32_t)imag:(uint32_t)imag;
   uint32_t peak=ar>ai?ar:ai;int down=peak?17-__builtin_clz(peak):0;if(down<0)down=0;
   hr=real>>down;hi=-(imag>>down);
   uint32_t norm=root((uint32_t)(hr*hr)+(uint32_t)(hi*hi));
   if(norm){hr=hr*32767/(int32_t)norm;hi=hi*32767/(int32_t)norm;}
   else hr=hi=0;
  }
  if(noise) {
   uint32_t phase=random_phase(s);
   unsigned old_bin=bin;
   if(smooth_phase && voiced && s->noise_bin_epoch[bin]+1!=epoch) {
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
   if(epoch>1 && s->noise_bin_epoch[old_bin]+1==epoch) {
    /* Advance by one hop and reduce jitter when a component moves.
     * At 1 kHz and above, use the average frequency so any remaining
     * jitter is centered around phase agreement halfway through the overlap. */
    int32_t jitter=(int32_t)phase/2;
    uint32_t advance=80u*old_bin;
    if(old_bin!=bin) {
     jitter/=2;
     if(bin>=64)advance=40u*(old_bin+bin);
    }
    const uint32_t hop_phase=advance<<23;
    phase=s->noise_phase[old_bin]+hop_phase+(uint32_t)jitter;
   }
   s->noise_bin_epoch[bin]=epoch;
   s->noise_phase[bin]=phase;
   int32_t exr=cosine(phase)>>15,exi=cosine(phase-0x40000000u)>>15;
   int32_t pr=voiced?exr:(hr*exr-hi*exi)>>15;
   int32_t pi=voiced?exi:(hi*exr+hr*exi)>>15;
   r[bin]=rsvc_mul_q15(harmonic,pr);i[bin]=rsvc_mul_q15(harmonic,pi);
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
   const uint32_t norm=root((uint32_t)(real*real)+(uint32_t)(imag*imag));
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
 /* Advance past the unused random draws so subsequent slices keep their phases. */
 if(noise_amp)
  for(int m=L;m<noise_grid_harmonics;m++)(void)random_phase(s);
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
  /* When the pitch changes sharply, the new harmonics belong to the
   * new pitch throughout the fade. Reading them along the previous
   * trajectory shifts their spectrum and can create a short burst. */
  const bool incompatible_pitch=8u*wo>11u*prior_wo||8u*prior_wo>11u*wo;
  if(pitch_jump||!s->previous_half_voiced||incompatible_pitch)
   left=(rsvc_pitch_glide){glide.phase-80u*wo,wo,wo};
  s->phase=synthesize_periodic(pcm,left,glide,periodic,L,r,i);
 } else s->phase+=clock_wo*80u;
 s->previous_glide=glide;
 const bool unvoiced_overlap=!voiced && !s->previous_half_voiced;
 s->previous_half_voiced=voiced!=0;
 /* Complementary raised-cosine weights reach each window center with
  * zero slope and unit total gain throughout the overlap. */
 uint32_t peak=pcm[0]<0?0u-(uint32_t)pcm[0]:(uint32_t)pcm[0];
 for(unsigned j=1;j<80;j++) {
  const int32_t rise=rsvc_overlap_rise[j];
  if(delay_attack) {
   /* The stored waveform already has the falling cosine factor.
    * Keep more of it early in a sharp upward transition. */
   const int32_t old=s->overlap[79+j];
   const int32_t keep=rise/2;
   const int32_t enter=rise-mul(keep,(1<<30)-rise,30);
   s->overlap[j-1]=clamp32((int64_t)old+mul(old,keep,30)+mul(pcm[432+j],enter,30));
  } else {
   s->overlap[j-1]=s->overlap[79+j]+mul(pcm[432+j],rise,30);
  }
  /* Two noise windows can be partly decorrelated. Restore the small
   * loss of power at the center while keeping unit gain at the edges. */
  if(unvoiced_overlap) {
   const int32_t shape=mul(rise,(1<<30)-rise,30);
   const int32_t correction=shape*3/8;
   const int32_t sample=s->overlap[j-1];
   s->overlap[j-1]=clamp32((int64_t)sample+mul(sample,correction,30));
  }
  const int32_t sample=s->overlap[j-1];
  const uint32_t magnitude=sample<0?0u-(uint32_t)sample:(uint32_t)sample;
  if(magnitude>peak)peak=magnitude;
  s->overlap[79+j]=mul(pcm[j],(1<<30)-rise,30);
 }
 s->overlap[79]=pcm[0];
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
 peak>>=8;
 s->last_pcm_peak=peak>32767u?32767u:peak;
 for(unsigned j=0;j<80;j++)out[j]=q8_to_pcm(s->overlap[j]);
}

void rsvc_init_decoder(rsvc_decoder *s,const int16_t mean[spectral_order])
{
 memset(s,0,sizeof *s);s->random=1;s->mixed_random=1;s->wo=26843546;
 s->previous_glide=(rsvc_pitch_glide){0u-s->wo*80u,s->wo,s->wo};
 for(unsigned j=0;j<spectral_order;j++) {
  s->lsp[j]=(uint32_t)(((uint64_t)j<<31)/(spectral_order+1));
  s->previous_endpoint[j]=mean[j];
 }
}

static uint32_t spectral_turns(int32_t endpoint)
{
 /* Split 2^32 / 64000 so both products fit in uint32_t. */
 const uint32_t frequency=(uint32_t)endpoint;
 return frequency*67108u+(frequency*55296u)/64000u;
}

bool rsvc_synthesize_frame_20ms(rsvc_decoder *s,int16_t *speech,
                                  unsigned wi,unsigned ei,unsigned first,unsigned last)
{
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
 const int32_t midpoint_gain=(s->energy+energy)/2;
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
  int32_t *noise_amp=NULL;
  int32_t regular_grid_amp[81];
  if(mask&1u) {
   s->last_low_voiced_wo=wo;
   s->noise_grid_halves_left=noise_grid_hold_halves;
  } else if(s->noise_grid_halves_left) {
   --s->noise_grid_halves_left;
   if(!mask) {
    const uint32_t last_voiced=s->last_low_voiced_wo;
    const uint32_t difference=pitch>last_voiced?pitch-last_voiced:last_voiced-pitch;
    wo=difference<=last_voiced/5?pitch:last_voiced;
    if(wo!=noise_grid_wo)noise_amp=regular_grid_amp;
   }
  }
  unsigned L=0x80000000u/wo;
  if(L>80)L=80;
  if(half)
   memcpy(ls,lsp,sizeof ls);
  else
   for(unsigned j=0;j<spectral_order;j++)ls[j]=s->lsp[j]/2+lsp[j]/2;
  amplitudes(s,ls,wo,L,half?energy:midpoint_gain,re,im,amp,noise_amp,background);
  /* Fade in the first aperiodic component over one FFT bin (15.625 Hz)
   * below the 150 Hz cutoff. A hard switch can cause a bass level step. */
  enum { first_noise_cutoff=80530637u, first_noise_fade=1u<<23, first_noise_floor=1049 };
  if(!(mask&1u)&&wo<first_noise_cutoff) {
   const uint32_t fade_start=first_noise_cutoff-first_noise_fade;
   int32_t weight=first_noise_floor;
   if(wo>fade_start) {
    const int32_t position=(int32_t)((wo-fade_start)>>8);
    weight+=(position*((1<<15)-first_noise_floor))>>15;
   }
   amp[1]=mul(amp[1],weight,15);
  }
  /* A lone voiced half starts at its coded pitch. On a drop beyond 5:4,
   * fading in on the faster trajectory shifts the harmonics up. */
  const bool release_jump=!half && (first&1u) && !last && s->voiced && 4u*s->wo>5u*wo;
  synthesize(s,speech+half*80,start,wo,L,mask,(half&&jump)||release_jump,delay_attack,amp,re,im,noise_amp);
 }
 s->wo=endpoint_pitch;s->voiced=last!=0;s->energy=energy;memcpy(s->lsp,lsp,sizeof lsp);
 return (first|last)!=0;
}

static const int16_t *pitch_window_spectrum(const rsvc_encoder *s)
{
 return s->pitch_spectrum;
}

static int32_t clamp32(int64_t x) {return x>INT32_MAX?INT32_MAX:x<INT32_MIN?INT32_MIN:(int32_t)x;}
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
 memmove(s->speech,s->speech+80,240*sizeof *s->speech);
 memcpy(s->speech+240,speech,80*sizeof *speech);
 /* Clean the LPC and gain input. Keep the original pitch signal to avoid
  * interpreting the steep filter's decaying response as a lower pitch. */
 memmove(s->filtered_speech,s->filtered_speech+80,240*sizeof *s->filtered_speech);
 for(unsigned i=240;i<320;i++) {
  s->filtered_speech[i]=filter_encoder_input(s,s->speech[i]);
  int32_t x=(int32_t)s->speech[i]*s->speech[i];
  int32_t y=clamp32((int64_t)x-s->memx+mul(s->memy,1020054733,30));
  s->memx=x;s->memy=y;s->square[i]=y==INT32_MAX?y:y+1;
 }
 memmove(s->filtered,s->filtered+16,48*sizeof(int32_t));
 for(unsigned i=0;i<16;i++)
  s->filtered[48+i]=rsvc_pitch_decimator(s->square+240+5*i);
 memmove(s->square,s->square+80,240*sizeof(int32_t));
}
static unsigned pitch_estimate(rsvc_encoder *s) {
 int32_t *input=s->input,*re=s->re,*im=s->im;uint32_t *power=s->power;
 for(unsigned i=0;i<64;i++)input[i]=rsvc_mul_q15(s->filtered[i],c2_nlp_window[i]);
 rsvc_fft64(input,re,im);
 uint32_t peak=1;for(unsigned i=0;i<257;i++){
  uint32_t a=re[i]<0?0u-(uint32_t)re[i]:(uint32_t)re[i],b=im[i]<0?0u-(uint32_t)im[i]:(uint32_t)im[i];
  if(a>peak)peak=a;
  if(b>peak)peak=b;
 }
 int down=20-__builtin_clz(peak);if(down<0)down=0;
 /* The main peak search reads bins 16 through 128. Subharmonics may
  * also check bin 15 as the neighbor of their first candidate. */
 for(unsigned i=15;i<=128;i++){int32_t a=re[i]>>down,b=im[i]>>down;power[i]=(uint32_t)(a*a+b*b);}
 unsigned best=16;uint32_t maximum=0;
 for(unsigned i=16;i<=128;i++)if(power[i]>maximum){best=i;maximum=power[i];}
 unsigned candidate=best;
 for(unsigned multiple=2;best/multiple>=16;multiple++) {
  unsigned b=best/multiple,lo=b*4/5,hi=b*6/5;if(lo<16)lo=16;
  uint32_t threshold=(uint32_t)((uint64_t)maximum*3/((s->previous_bin>lo&&s->previous_bin<hi)?20:10));
  unsigned at=lo;uint32_t max=0;
  for(unsigned i=lo;i<=hi;i++)if(power[i]>max){max=power[i];at=i;}
  if(max>threshold&&at>0&&at<256&&max>power[at-1]&&max>power[at+1])candidate=at;
 }
 s->previous_bin=candidate;
 return 655360/candidate; /* period in Q8 samples, 512 * 5 / bin */
}
static uint32_t bin_step(unsigned period)
{
 /* Split 2^33 as twice UINT32_MAX plus two. Q8 pitch periods are small
  * enough to finish the quotient from the doubled 32-bit remainder. */
 const uint32_t half=UINT32_MAX/period;
 const uint32_t remainder=UINT32_MAX-half*period+1;
 return 2*half+(remainder==period?2u:2*remainder>=period);
}
static unsigned refine_pitch(const uint32_t power[257],unsigned period) {
 for(unsigned stage=0;stage<2;stage++) {
  unsigned L=period/512; /* Each search uses its current pitch model. */
  if(L>80)L=80;
  int span=stage?256:1280,step=stage?64:256;
  uint32_t maximum=0;unsigned best=period;
  for(int p=(int)period-span;p<=(int)period+span;p+=step) {
   if(p<256)continue;
   uint32_t delta=bin_step((unsigned)p),bin=delta,total=0;
   /* Most trial harmonics stay in the stored half of the real FFT.
    * Mirror bins on demand if a candidate reaches beyond Nyquist. */
   const unsigned last=(L*delta+32768)>>16;
   if(last<=256) {
    for(unsigned m=1;m<=L;m++,bin+=delta)total+=power[(bin+32768)>>16];
   } else {
    for(unsigned m=1;m<=L;m++,bin+=delta) {
     const unsigned b=(bin+32768)>>16;
     if(b<512)total+=power[b>256?512-b:b];
    }
   }
   if(total>maximum){maximum=total;best=(unsigned)p;}
  }
  period=best;
 }
 if(period<20*256)period=20*256;
 if(period>160*256)period=160*256;
 return period;
}

/* Split the 32-bit sample so both products with a signed Q15 window
 * coefficient fit in 32 bits. */
static int32_t scale_by_window(int32_t value, int16_t window)
{
 const int32_t high = value >> 16;
 const int32_t low = (uint16_t)value;
 return (high * window) * 2 + ((low * window) >> 15);
}

static int32_t projection_q15(int32_t sum,uint32_t energy)
{
 if(energy<(1u<<28))return (int32_t)((int64_t)sum*32768/energy);
 /* Both sums have magnitude below 2^29. Divide by the upper bits of
  * the energy to get an upper bound, then remove the truncation error.
  * The bound can exceed the exact quotient by at most four. */
 const uint32_t magnitude=sum<0?0u-(uint32_t)sum:(uint32_t)sum;
 uint32_t estimate=(2*magnitude)/(energy>>14);
 const int64_t exact=(int64_t)magnitude<<15;
 int64_t product=rsvc_mul_wide((int32_t)estimate,(int32_t)energy);
 while(product>exact) {
  product-=energy;
  estimate--;
 }
 return sum<0?-(int32_t)estimate:(int32_t)estimate;
}

static uint32_t harmonic_fit_error(const rsvc_encoder *s,const int16_t *window,
                                   unsigned first,unsigned end,int offset)
{
 /* FFT components are bounded by 4096 and both window sums are below 92000. */
 int32_t nr=0,ni=0;
 uint32_t den=0;
 for(unsigned k=first;k<end;k++) {
  const int32_t w=window[offset+(int)k];
  nr+=s->re[k]*w;ni+=s->im[k]*w;den+=(uint32_t)(w*w);
 }
 if(!den)return UINT32_MAX;
 const int32_t ar=projection_q15(nr,den),ai=projection_q15(ni,den);
 /* A projection spans at most 26 complex bins. Its residual norm is
  * at most sqrt(52) times 4096 plus two rounding units per component. */
 uint32_t error=0;
 for(unsigned k=first;k<end;k++) {
  const int16_t w=window[offset+(int)k];
  const int32_t dr=s->re[k]-scale_by_window(ar,w),di=s->im[k]-scale_by_window(ai,w);
  error+=(uint32_t)(dr*dr+di*di);
 }
 return error;
}

static int voicing(rsvc_encoder *s,unsigned period) {
 const int16_t *window=pitch_window_spectrum(s);
 const uint32_t *power=s->power;
 unsigned step=bin_step(period),L=period/512;
 if(L>80)L=80;
 /* Same 0.95*pi guard used by the Codec2 analysis model. */
 if(L*51200>=period*95)L--;
 uint64_t low=1,high=1,signal=1,error=1;
 /* Adjacent harmonics share a boundary. L and step come from the same
  * period, keeping the Q17 bin boundaries below 2^26. */
 unsigned edge=step+65536;
 for(unsigned m=1;m<=L;m++) {
  const unsigned am=edge>>17;
  edge+=2*step;
  unsigned bm=edge>>17;
  if(bm>256)bm=256;
  uint32_t energy=0;
  for(unsigned k=am;k<bm;k++)energy+=power[k];
  if(m<=L/2){low+=energy;if(m<=L/4)signal+=energy;}
  if(m>=L/2)high+=energy;
 }
 /* The first quarter of the harmonics stays below bin 77. */
 edge=step+131071;
 s->fit_period=period;
 for(unsigned m=1;m<=L/4;m++) {
  const unsigned al=edge>>17;
  edge+=2*step;
  const unsigned bl=edge>>17;
  int offset=(int)((256u<<16)-m*step+32768)>>16;
  if(offset< -(int)al)offset=-(int)al;
  if(offset+(int)bl>=512)offset=511-(int)bl;
  const uint32_t residual=harmonic_fit_error(s,window,al,bl,offset);
  s->fit_error[m-1]=residual;
  if(residual!=UINT32_MAX)error+=residual;
 }
 int voiced=signal*10000>error*39811; /* 6 dB */
 if(!voiced&&low>high*10)voiced=1;
 if(voiced&&(low*10<high||(period>=34133&&low*10000<high*3981)))voiced=0;
 return voiced;
}
static int32_t chebyshev(const int32_t *q,int32_t x,unsigned half) {
 int32_t b1=0,b2=0;
 for(unsigned j=0;j<half;j++){int32_t b=(int32_t)((uint32_t)q[j]+m17_smul_shift(x,b1,29)-(uint32_t)b2);b2=b1;b1=b;}
 return (int32_t)((uint32_t)q[half]+m17_smul_shift(x,b1,30)-(uint32_t)b2);
}
static uint32_t acos_turn(int32_t x) {
 unsigned lo=0,hi=2048;
 while(lo+1<hi){unsigned m=(lo+hi)/2;if(c2_cos[m]>=x)lo=m;else hi=m;}
 uint32_t d=(uint32_t)(c2_cos[lo]-c2_cos[hi]);
 uint32_t f=d?(uint32_t)(((uint64_t)(c2_cos[lo]-x)<<20)/d):0;
 if(f>1048576)f=1048576;
 return (lo<<20)+f;
}
static unsigned lpc_lsps(const int32_t *ak,uint32_t *lsps,unsigned order) {
 const unsigned half=order/2;
 int32_t p[spectral_order/2+1],q[spectral_order/2+1];p[0]=q[0]=1<<22;
 for(unsigned i=1;i<=half;i++){
  p[i]=clamp32((int64_t)ak[i]+ak[order+1-i]-p[i-1]);
  q[i]=clamp32((int64_t)ak[i]-ak[order+1-i]+q[i-1]);
 }
 for(unsigned i=0;i<half;i++){p[i]=clamp32(2ll*p[i]);q[i]=clamp32(2ll*q[i]);}
 for(unsigned which=0;which<2;which++) {
  int32_t *a=which?q:p;uint32_t peak=1;
  for(unsigned i=0;i<=half;i++){uint32_t v=a[i]<0?0u-(uint32_t)a[i]:(uint32_t)a[i];if(v>peak)peak=v;}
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
                            const int32_t bandwidth[spectral_order+1],int32_t *gain) {
 uint32_t peak=1;
 for(unsigned i=21;i<300;i++){uint32_t a=windowed[i]<0?0u-(uint32_t)windowed[i]:(uint32_t)windowed[i];if(a>peak)peak=a;}
 int down=18-__builtin_clz(peak);int16_t samples[279];
 for(unsigned i=0;i<279;i++)samples[i]=(int16_t)shift32(windowed[21+i],down);
 int32_t r[spectral_order+1],a[spectral_order+1]={1<<22};
 const unsigned order=gain?10:spectral_order;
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
   a[j]=clamp32((int64_t)left+mul(k,right,30));
   if(j!=mirror)a[mirror]=clamp32((int64_t)right+mul(k,left,30));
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
 if(gain) {
  *gain=elog;
  return 0;
 }
 for(unsigned j=0;j<=spectral_order;j++)a[j]=mul(a[j],bandwidth[j],30);
 if(lpc_lsps(a,lsps,spectral_order)!=spectral_order)
  for(unsigned j=0;j<spectral_order;j++)lsps[j]=(uint32_t)(((uint64_t)j<<31)/spectral_order);
 enum { energy_levels=32 };
 int index=((elog-gain_headroom_q16+217706)*energy_levels+544264)/1088529;
 return index<0?0:index>=energy_levels?energy_levels-1:(unsigned)index;
}
void rsvc_init_encoder(rsvc_encoder *s,const int16_t mean[spectral_order])
{
 memset(s,0,sizeof *s);for(unsigned i=0;i<320;i++)s->speech[i]=1;s->previous_bin=16;
 for(unsigned j=0;j<spectral_order;j++)
  s->previous_endpoint[j]=mean[j];
}
/* The extra onset searches make the fixed-length correlation loops hot
 * on the radio. Unroll them on C-SKY targets. */
#if defined(__csky__)
#pragma GCC push_options
#pragma GCC optimize ("unroll-loops")
#endif
#include "octave_check.h"
#if defined(__csky__)
#pragma GCC pop_options
#endif

/* Compare repeatability at half and one third of a confirmed period. */
static unsigned check_shorter_period(rsvc_encoder *s,unsigned period,int *correlation)
{
 enum { minimum_short_correlation = 768, correlation_advantage = 154 };
 unsigned previous_lag=0;
 const int current_score=octave_best_period(s->input,period,&previous_lag);
 int best_score=current_score+correlation_advantage-1;
 if(best_score<minimum_short_correlation-1)best_score=minimum_short_correlation-1;

 unsigned selected=period;
 unsigned octave_lag=0;
 int octave_score=INT_MIN;
 for(unsigned divisor=2;divisor<=3;divisor++) {
  const unsigned target=period/divisor;
  if(target<20*256)continue;
  const unsigned nearby_first=target*9/(10*256);
  const unsigned first=nearby_first>20?nearby_first:20;
  const unsigned last=(target*11+10*256-1)/(10*256);
  unsigned best_lag=0;
  const int score=octave_best_range(s->input,first,last,&best_lag);
  if(divisor==2) {
   octave_score=score;
   octave_lag=best_lag;
  }
  if(best_lag && score>best_score && voicing(s,best_lag*256)) {
   best_score=score;
   selected=best_lag*256;
   *correlation=score;
  }
 }
 /* Use the recent pitch to resolve an ambiguous octave. The shorter
  * period must still fit the current waveform and pass its voicing check. */
 if(selected==period && s->previous_voiced_period &&
    octave_score>=octave_score_one/2 && octave_score>current_score) {
  const unsigned prior=s->previous_voiced_period;
  const unsigned shorter=octave_lag*256;
  const unsigned change=shorter>prior?shorter-prior:prior-shorter;
  if(change<=prior/8 && voicing(s,shorter)) {
   selected=shorter;
   *correlation=octave_score;
  }
 }
 return selected;
}

/* Check waveform repetition at the spectral pitch candidate. */
static unsigned confirm_pitch(rsvc_encoder *s,unsigned period,int *correlation)
{
 const unsigned lag = (period + 128) / 256;
 enum { min_correlation = octave_score_one / 2 };
 *correlation=octave_period_correlation(s->input,lag);
 if(*correlation>=min_correlation)return period;

 const unsigned nearby_first = lag * 9 / 10;
 const unsigned first = nearby_first > 20 ? nearby_first : 20;
 const unsigned nearby_last = (lag * 11 + 9) / 10;
 const unsigned last = nearby_last < 160 ? nearby_last : 160;
 unsigned best_lag = 0;
 const int best_score = octave_best_range(s->input, first, last, &best_lag);
 if(best_score<min_correlation||!voicing(s,best_lag*256))return 0;
 *correlation=best_score;
 return best_lag*256;
}
static int difference_correlation(const int16_t speech[320], unsigned lag)
{
 const unsigned first=160-octave_comparison_radius-lag/2;
 octave_window_sums sums={0};
 int32_t cross=0;
 for(unsigned i=first;i<first+2*octave_comparison_radius;i+=2) {
  const int32_t a=((int32_t)speech[i+1]-speech[i-1])>>7;
  const int32_t b=((int32_t)speech[i+lag+1]-speech[i+lag-1])>>7;
  sums.x+=a;
  sums.y+=b;
  sums.xx+=a*a;
  sums.yy+=b*b;
  cross+=a*b;
 }
 return octave_normalized_score(sums,cross);
}

static bool fading_speech(const int16_t speech[320], unsigned lag)
{
 uint32_t before=0,after=0;
 /* Compare complete pitch cycles. Fixed 10 ms slices can have very
  * different power at different phases of the same sustained low note. */
 for(unsigned j=320-2*lag;j<320-lag;j+=2) {
  const int32_t a=speech[j]>>6,b=speech[j+lag]>>6;
  before+=(uint32_t)(a*a);
  after+=(uint32_t)(b*b);
 }
 return 3*after<2*before;
}

static bool weak_low_pitch(const rsvc_encoder *s,unsigned period,int correlation)
{
 enum { low_period=88*256, shape_match=780, difference_match=400 };
 if(period<=low_period)
  return false;
 const unsigned lag=(period+128)/256;
 if(period*16<=27u*s->previous_voiced_period && !fading_speech(s->speech,lag))
  return false;

 /* During a fade or a sudden drop below about 91 Hz, require agreement
  * in the smoothed waveform or in the faster changes between samples. */
 return correlation<shape_match&&difference_correlation(s->speech,lag)<difference_match;
}

/* A squared-envelope peak can identify a long multiple during a voiced
 * onset. Look for a shorter period with strong time and spectral support. */
#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static unsigned check_onset_period(rsvc_encoder *s,unsigned period)
{
 enum { minimum_period=70*256, minimum_score=930,
         short_reference=RSVC_SAMPLE_RATE*256/110 };
 if(period<minimum_period)return period;
 const unsigned prior=s->previous_voiced_period;
 const bool recent_short=prior && prior<short_reference && !s->unvoiced_pitch_halves;
 if(recent_short && period<=prior+prior/6)return period;

 const int32_t *centered=octave_centered_samples(s->input);
 const unsigned period_lag=(period+128)/256;
 int required=minimum_score;
 bool need_original=recent_short;
 for(unsigned divisor=8;divisor>=2;divisor--) {
  const unsigned lag=(period/divisor+128)/256;
  if(lag<19 || lag>62)continue;
  const unsigned first=lag>22?lag-2:20;
  unsigned best=0;
  const int score=octave_best_range(centered,first,lag+2,&best);
  if(score<required)continue;
  if(need_original) {
   const int32_t *samples=period_lag<=octave_centered_max_lag?centered:s->input;
   const int original=octave_period_correlation(samples,period_lag);
   if(original+64>required)required=original+64;
   need_original=false;
  }
  if(score>=required && voicing(s,best*256))
   return best*256;
 }
 return period;
}

/* A higher onset can fit at half its real frequency even before
 * the squared-envelope tracker settles. Require both time windows. */
#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static unsigned check_high_onset(rsvc_encoder *s,unsigned period,int correlation)
{
 const unsigned lag=(period+128)/256;
 if(lag<42 || lag>70 || (s->previous_voiced_period && !s->unvoiced_pitch_halves && period<=s->previous_voiced_period))return period;
 const unsigned target=(lag+1)/2;
 const unsigned first=target>22?target-2:20;
 unsigned candidate=0;
 const int old=octave_best_range(s->input,first,target+2,&candidate);
 if(old<950 || old-correlation<85)return period;
 const int latest=octave_period_correlation(octave_centered_samples(s->input),candidate);
 if(latest>=886 && voicing(s,candidate*256))return candidate*256;
 return period;
}

/* The larger pitch comparison is centered farther back. Confirm
 * the alternate cycle nearer the analysis time with a shorter window. */
static int late_period_fit(const int16_t speech[320],unsigned lag)
{
 enum { center=200, count=32 };
 const unsigned begin=center-count-lag/2;
 octave_window_sums sums={0};
 int32_t sumxy=0;
 for(unsigned j=begin;j<begin+2*count;j+=2) {
  const int32_t a=speech[j]>>6,b=speech[j+lag]>>6;
  sums.x+=a;
  sums.y+=b;
  sums.xx+=a*a;
  sums.yy+=b*b;
  sumxy+=a*b;
 }
 /* The normalizer expects 64 samples. Doubling sums reproduces the
  * denominator and numerator scaling without a second normalizer. */
 return octave_normalized_score((octave_window_sums){2*sums.x,2*sums.y,
                                 2*sums.xx,2*sums.yy},2*sumxy);
}

#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static unsigned recover_bass_period(rsvc_encoder *s,unsigned period,int *correlation)
{
 const unsigned lag=(period+128)/256;
 if(lag<40||lag>79)return period;
 const unsigned expected=lag*2;
 const unsigned prior=(s->previous_voiced_period+128)/256;
 const bool trusted_prior=!s->unvoiced_pitch_halves &&
                          expected*7<=prior*8 && prior*8<=expected*9;

 const int early_short=*correlation;
 if(early_short>968 && !trusted_prior)return period;
 const unsigned radius=expected/12u;
 const unsigned last=expected+radius<160?expected+radius:160;
 unsigned alternate=0;
 const int early_long=octave_best_range(s->input,expected-radius,last,&alternate);
 if(early_long<(trusted_prior?890:940) || early_long-early_short<(trusted_prior?-28:170))
  return period;

 const int late_long=late_period_fit(s->speech,alternate);
 const int late_short=late_period_fit(s->speech,lag);
 if(late_long>=(trusted_prior?862:884) && late_long-late_short>=(trusted_prior?0:144) &&
    voicing(s,alternate*256)) {
  *correlation=early_long;
  return alternate*256;
 }
 return period;
}

/* The full-strength pitch window favors higher estimates during
 * a fading low note. Check the recent bass pitch using a centered window. */
#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static unsigned recover_bass_voicing(const rsvc_encoder *s,int *correlation)
{
 const unsigned prior=(s->previous_voiced_period+128)/256;
 const unsigned radius=prior/14;
 const unsigned last=prior+radius<160?prior+radius:160;
 unsigned recovered=0;
 const int early=octave_best_range(s->input,prior-radius,last,&recovered);
 const bool gap=s->unvoiced_pitch_halves!=0;
 if(early<(gap?954:931) || late_period_fit(s->speech,recovered)<(gap?881:858))
  return 0;
 if(gap && recovered>=112) {
  /* A steady mains tone also repeats. Require upper-band energy
   * before recovering a bass period in the mains frequency range. */
  uint32_t low_power=0,upper_power=0;
  for(unsigned k=0;k<9;k++)low_power+=s->power[k]>>5;
  for(unsigned k=10;k<70;k++)upper_power+=s->power[k]>>5;
  if(upper_power<low_power/8)return 0;
 }
 *correlation=early;
 return recovered*256;
}

/* A long FFT lag is easily produced by isolated low-frequency
 * events. Keep a bass estimate when the waveform confirms it. */
static bool weak_bass_candidate(const rsvc_encoder *s,unsigned period,int correlation)
{
 const unsigned lag=(period+128)/256;
 return lag>=108 &&
        correlation<840 &&
        late_period_fit(s->speech,lag)<835 &&
        difference_correlation(s->speech,lag)<710;
}

/* Recheck marginal low bands against the waveform. Keep this outside the
 * hot harmonic fit loop on the radio. */
#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static bool recover_low_band(const rsvc_encoder *s,unsigned period,unsigned prior,
                             uint64_t signal,uint64_t error)
{
 /* At low pitch many harmonics share the low band. Require repetition
  * in both speech windows to retain periodicity. */
 if(period>80*256) {
  const unsigned lag=(period+128)/256;
  return signal*8>error*11 && octave_period_correlation(s->input,lag)>=925 &&
         late_period_fit(s->speech,lag)>=852;
 }

 /* Require a voiced predecessor at a similar pitch and repetition
  * in both the older and newer parts of the analysis window. */
 if(!prior || signal*5<=error*8)return false;
 const unsigned difference=period>prior?period-prior:prior-period;
 if(difference>prior/8)return false;
 const unsigned lag=(period+128)/256;
 const unsigned first=lag>23?lag-3:20,last=lag+3;
 unsigned recent=0;
 const int confirmed=octave_best_range(s->input,first,last,&recent);
 return confirmed>=864 &&
        octave_period_correlation(octave_centered_samples(s->input),recent)>=640;
}

enum { pitch_recovered = 2 };

static M17_TX_HOT unsigned analyze_voicing(rsvc_encoder *s,int *voiced)
{
 int32_t *input=s->input,*re=s->re,*im=s->im;
 uint32_t *power=s->power;
 unsigned initial=pitch_estimate(s);
 s->fit_period=0;
 /* The pitch models are synthesized 5 ms later than the corresponding
  * LPC analysis centers. Move the pitch window to those model times
  * using samples already available in each 10 ms analysis step. */
 enum { radius=lpc12_pitch_window_size/2, low_pitch_period=96*256 };
 if(initial>low_pitch_period) {
  /* The longer window gives bass voices another part of a pitch cycle.
   * Use the same template as that window for both voicing fits. */
  s->pitch_spectrum=c2_window_spectrum;
  memset(input+140,0,(373-140)*sizeof *input);
  for(unsigned j=21;j<300;j++)
   input[(512+j-160)&511u]=((int32_t)s->speech[j]*c2_window[j])>>15;
 } else {
  s->pitch_spectrum=lpc12_pitch_spectrum;
  memset(input+lpc12_pitch_window_size-radius,0,(512-lpc12_pitch_window_size)*sizeof *input);
  for(unsigned j=0;j<lpc12_pitch_window_size;j++) {
   const unsigned bin=(512+j-radius)&511u;
   const int32_t sample=s->speech[lpc12_pitch_window_center-radius+j];
   input[bin]=sample*lpc12_pitch_window[j]>>15;
  }
 }
 rsvc_fft(input,re,im);
 uint32_t peak=1;for(unsigned j=0;j<257;j++){
  uint32_t a=re[j]<0?0u-(uint32_t)re[j]:(uint32_t)re[j],b=im[j]<0?0u-(uint32_t)im[j]:(uint32_t)im[j];if(a>peak)peak=a;if(b>peak)peak=b;}
 int shift=20-__builtin_clz(peak);if(shift<0)shift=0;
 for(unsigned j=0;j<257;j++){re[j]>>=shift;im[j]>>=shift;power[j]=(uint32_t)(re[j]*re[j]+im[j]*im[j]);}
 unsigned period=refine_pitch(power,initial);
 *voiced=voicing(s,period);
 const bool can_recover=octave_can_recover(s->previous_voiced_period);
 const bool bass_history=s->previous_voiced_period>80*256 && s->previous_voiced_period<=160*256 &&
                         s->unvoiced_pitch_halves<=2;
 if (*voiced && initial <= RSVC_SAMPLE_RATE * 256 / 160 &&
     period <= RSVC_SAMPLE_RATE * 256 / 145) {
  /* The FFT has consumed input. Reuse it for the octave check. */
  const unsigned lower = octave_lower_period(s->speech, initial, input);
  if (lower) {
   const unsigned candidate = refine_pitch(power, lower);
   if (voicing(s, candidate))
    period = candidate;
  }
 } else if(*voiced || can_recover
           || bass_history
 ) {
  octave_filter_speech(s->speech, input);
 }
 int correlation=0;
 if(*voiced) {
  const unsigned confirmed=confirm_pitch(s,period,&correlation);
  if(confirmed)period=check_shorter_period(s,confirmed,&correlation);
  else *voiced=0;
  if(*voiced&&weak_low_pitch(s,period,correlation))
   *voiced = 0;
 }
 if(*voiced) {
  const unsigned onset=check_onset_period(s,period);
  if(onset!=period) {
   period=onset;
   correlation=octave_period_correlation(input,(period+128)/256);
  }
  const unsigned high_onset=check_high_onset(s,period,correlation);
  if(high_onset!=period) {
   period=high_onset;
   correlation=octave_period_correlation(input,(period+128)/256);
  }
 }
 if(*voiced && weak_bass_candidate(s,period,correlation))*voiced=0;
 if(can_recover) {
  const unsigned recovered=octave_recover_pitch_with_ties(input,s->previous_voiced_period,period,
                                                        *voiced,!s->unvoiced_pitch_halves);
  if(recovered) {
   period=recovered;
   *voiced=pitch_recovered;
   correlation=octave_period_correlation(input,(period+128)/256);
  }
 }
 if(*voiced)period=recover_bass_period(s,period,&correlation);
 if(!*voiced && bass_history) {
  const unsigned recovered=recover_bass_voicing(s,&correlation);
  if(recovered){period=recovered;*voiced=1;}
 }
 /* Reuse the correlation from the selected repetition check. */
 s->pitch_tolerance_q16=0;
 if(*voiced) {
  enum { tolerance_limit=1966, strong_correlation=922, correlation_span=410 };
  unsigned tolerance=0;
  if(correlation<strong_correlation)
   tolerance=(unsigned)(strong_correlation-correlation)*tolerance_limit/correlation_span;
  unsigned prior=s->previous_voiced_period;
  if(s->unvoiced_pitch_halves)prior=0;
  if(prior) {
   const unsigned change=prior>period?prior-period:period-prior;
   if(change<=prior/8) {
    const unsigned motion=change*32768u/period;
    if(motion>tolerance)tolerance=motion;
   }
  }
  s->pitch_tolerance_q16=tolerance<tolerance_limit?tolerance:tolerance_limit;
 }
 /* Keep a reference for octave recovery across up to 20 ms of unvoiced
  * speech. The motion estimate above uses consecutive voiced halves. */
 if(*voiced) {
  s->previous_voiced_period=period;
  s->unvoiced_pitch_halves=0;
 } else if(s->previous_voiced_period && ++s->unvoiced_pitch_halves>2) {
  s->previous_voiced_period=0;
 }
 return period;
}

static M17_TX_HOT unsigned band_mask(const rsvc_encoder *s,unsigned period,bool low_band_only,unsigned prior)
{
 const int16_t *window=pitch_window_spectrum(s);
 const unsigned step=bin_step(period);
 const unsigned max_span=step/3;
 const unsigned tolerance=s->pitch_tolerance_q16;
 unsigned L=period/512;
 if(L*51200>=period*95)L--;
 uint64_t signal[voicing_bands]={0}, error[voicing_bands]={0};
 for(unsigned m=1;m<=L;m++) {
  const unsigned center=m*step;
  const unsigned band=voicing_band(center<<7);
  if(low_band_only && band)
   break;
  const unsigned first=(center-step/2+65535)>>16;
  unsigned end=(center+step/2+65535)>>16;
  if(end>256)end=256;
  const int offset=(int)((256u<<16)-center+32768)>>16;
  uint32_t energy=0;
  for(unsigned k=first;k<end;k++)energy+=s->power[k];
  signal[band]+=energy;
  /* A voiced check already evaluated the nominal fit for the first
   * quarter. Its right edge is one bin later if the half-bin calculation
   * lands exactly on an integer bin with an odd step. */
  const bool shared=s->fit_period==period&&m<=L/4&&
                    (!(step&1u)||((center+step/2)&65535u));
  uint32_t best=shared?s->fit_error[m-1]:harmonic_fit_error(s,window,first,end,offset);
  if(best==UINT32_MAX)continue;
  /* Express fundamental uncertainty at this harmonic, then restrict the
   * template search to at most one-third of the harmonic spacing. */
  /* Tolerance fits in 16 bits. Split the product at the bin boundary
   * to keep the exact shifted result in native-width arithmetic. */
  unsigned span=(center>>16)*tolerance+((center&65535u)*tolerance>>16);
  if(span>max_span)span=max_span;
  const int bins=(int)(span>>16);
  for(int shift=1;shift<=bins;shift++) {
   const uint32_t left=harmonic_fit_error(s,window,first,end,offset-shift);
   const uint32_t right=harmonic_fit_error(s,window,first,end,offset+shift);
   if(left<best)best=left;
   if(right<best)best=right;
  }
  error[band]+=best;
 }
 /* The selected LPC-12 baseline allows 25% unexplained energy in each band. */
 enum { error_weight = 4, signal_weight = 1 };
 unsigned mask=0;
 for(unsigned band=0;band<voicing_bands;band++)
  if(error[band]*error_weight<signal[band]*signal_weight)mask|=1u<<band;
 /* Allow up to 31.25% unexplained energy in the upper bands when
  * the low band supports a stable high fundamental. */
 if((mask&1u) && period<=48*256 && s->pitch_tolerance_q16<=1450) {
  for(unsigned band=1;band<voicing_bands;band++)
   if(error[band]*16<signal[band]*5)mask|=1u<<band;
 }
 if(!(mask&1u) && octave_low_band_voiced(s->input,period,signal[0],error[0]))
  mask|=1u;
 if(!(mask&1u) && recover_low_band(s,period,prior,signal[0],error[0]))mask|=1u;
 return mask;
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

static void lsp_to_spectral_vector(const uint32_t lsps[spectral_order],int32_t target[spectral_order])
{
 for(unsigned j=0;j<spectral_order;j++) {
  uint32_t low;
  const uint32_t high=m17_product_hi(lsps[j],64000u,&low);
  target[j]=(int32_t)(high+(low>>31));
 }
}

M17_TX_HOT void rsvc_analyze_frame_20ms(rsvc_encoder *s,const int16_t *speech,
                                         rsvc_frame_parameters *frame,int32_t target[spectral_order])
{
 int first_voiced,voiced;
 uint32_t lsps[spectral_order];
 nlp_advance(s,speech);
 unsigned prior=s->previous_low_voice?s->previous_voiced_period:0;
 const unsigned first_period=analyze_voicing(s,&first_voiced);
 const unsigned first=first_voiced?band_mask(s,first_period,false,prior):0;
 nlp_advance(s,speech+80);
 prior=(first&1u)?s->previous_voiced_period:0;
 unsigned period=analyze_voicing(s,&voiced);
 const unsigned last_mask=voiced?band_mask(s,period,false,prior):0;
 s->previous_low_voice=(last_mask&1u)!=0;
 /* Preserve the pitch estimate in packets with two unvoiced halves. */
 if(!last_mask && first)period=first_period;
 else if(first&last_mask&1u) {
  /* Compensate for the remaining lag in the smoothed period estimates. */
  const int movement=(int)period-(int)first_period;
  const int limit=(int)(period/8);
  /* Extrapolate only when the latest pitch estimate supports the motion. */
  if(movement> -limit && movement<limit && s->pitch_tolerance_q16<1100)
   period=(unsigned)((int)period+movement/8);
 }
 uint32_t wo=(uint32_t)(((uint64_t)1<<40)/period);
 int wi=((int32_t)wo-26843546+734003)/1468006;if(wi<0)wi=0;if(wi>127)wi=127;
 /* Gain and formants keep their own analysis window. */
 for(unsigned j=21;j<300;j++)s->windowed[j]=((int32_t)s->filtered_speech[j]*c2_window[j])>>15;
 /* Preserve more formant definition around transitions. Keep extra
  * widening when both halves sustain a periodic low band. */
 const int32_t *bandwidth=clean_lpc_bandwidth[(first&last_mask&1u)!=0];
 const unsigned ei=lpc_analyze(s->windowed,lsps,bandwidth,NULL);
 lsp_to_spectral_vector(lsps,target);
 frame->pitch=(unsigned)wi;
 frame->gain=ei;
 frame->first_mask=first;
 frame->last_mask=last_mask;
 frame->valid_lsp=lsps[0]!=0;
 spectral_weights(s->power,target,frame->weights);
}
