/* SPDX-License-Identifier: GPL-3.0-only */
#include "pitch_tracker.h"

#include <limits.h>
#include <string.h>

#include "fixed_codec.h"
#include <fixed_tables.h>
#include "nlp_filter.h"
#include "wide_math.h"

RSVC_PITCH_API void rsvc_pitch_init(rsvc_pitch_state *state)
{
    memset(state, 0, sizeof *state);
    for (unsigned i = 0; i < 320; ++i)
        state->speech[i] = 1;
    state->previous_bin = 16;
}

#if !defined(RSVC_RATE) || RSVC_RATE == 600 || RSVC_RATE == 1200
RSVC_PITCH_API bool rsvc_pitch_voiced(const rsvc_pitch_state *state, rsvc_pitch_estimate estimate,
                                     unsigned previous_period)
{
    if (estimate.voicing == pitch_recovered)
        return (rsvc_pitch_band_mask(state, estimate.period_q8, true, previous_period) & 1u) != 0;
    return estimate.voicing != 0;
}
#endif

static const int16_t *pitch_window_spectrum(const rsvc_pitch_state *s)
{
 return s->pitch_spectrum;
}

RSVC_PITCH_API void rsvc_pitch_advance(rsvc_pitch_state *s,const int16_t speech[80]) {
#if !defined(RSVC_RATE) || RSVC_RATE == 600
 s->pitch_samples_seen+=80;
#endif
 memmove(s->speech,s->speech+80,240*sizeof *s->speech);
 memcpy(s->speech+240,speech,80*sizeof *speech);
 enum { decimator_history=rsvc_pitch_fir_taps-1 };
 _Static_assert(sizeof s->square/sizeof s->square[0]==80+decimator_history,
                "Pitch decimator storage must fit the history and one hop");
 int32_t *input=s->square+decimator_history;
 for(unsigned i=0;i<80;i++) {
  const int32_t x=(int32_t)s->speech[240+i]*s->speech[240+i];
  /* The feedback is the difference between input power and its
   * smoothed value, both in [0, 2^30]. The decayed feedback and
   * the new power difference therefore add within signed 32 bits. */
  const int32_t feedback=(int32_t)m17_smul_shift(s->memy,1020054733,30);
  const int32_t y=x-s->memx+feedback;
  s->memx=x;s->memy=y;input[i]=y+1;
 }
 memmove(s->filtered,s->filtered+16,48*sizeof(int32_t));
 for(unsigned i=0;i<16;i++)
  s->filtered[48+i]=rsvc_pitch_decimator(input+5*i);
 memmove(s->square,s->square+80,decimator_history*sizeof *s->square);
}
/* OR-ing the magnitudes preserves the highest set bit for normalization. */
static unsigned pitch_estimate(rsvc_pitch_state *s) {
 int32_t *input=s->input,*re=s->re,*im=s->im;uint32_t *power=s->power;
 for(unsigned i=0;i<64;i++)input[i]=rsvc_mul_q15(s->filtered[i],c2_nlp_window[i]);
 rsvc_fft64(input,re,im);
 uint32_t peak=1;for(unsigned i=0;i<257;i++){
  uint32_t a=re[i]<0?0u-(uint32_t)re[i]:(uint32_t)re[i],b=im[i]<0?0u-(uint32_t)im[i]:(uint32_t)im[i];
  peak|=a|b;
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
  /* Each normalized FFT component has magnitude at most 4096.
   * Tripling the sum of their squares fits in 32 bits. */
  const uint32_t threshold=maximum*3u/((s->previous_bin>lo&&s->previous_bin<hi)?20u:10u);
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

static uint32_t harmonic_fit_error(const rsvc_pitch_state *s,const int16_t *window,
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

#if defined(RSVC_RATE) && RSVC_RATE == 3200

/* The 320-word octave buffer uses the beginning of the FFT input array.
 * Use the following 129 words for cumulative power every two bins.
 * Prefix arithmetic wraps in uint32_t. Each requested range fits in one word. */
static inline uint32_t fft_band_power(const rsvc_pitch_state *s,unsigned first,unsigned end)
{
 if(end<=first)return 0;
 const uint32_t *power=s->power;
 const uint32_t *even_sum=(const uint32_t *)(s->input+320);
 const uint32_t last=even_sum[end>>1]+(end&1u)*power[end&~1u];
 const uint32_t begin=even_sum[first>>1]+(first&1u)*power[first&~1u];
 return last-begin;
}

#else
static inline uint32_t fft_band_power(const rsvc_pitch_state *s,unsigned first,unsigned end)
{
 uint32_t sum=0;
 for(unsigned k=first;k<end;k++)sum+=s->power[k];
 return sum;
}
#endif

static unsigned voicing_edge(unsigned harmonics,unsigned step)
{
 const unsigned bin=((2*harmonics+1)*step+65536)>>17;
 return bin>256?256:bin;
}

static int voicing(rsvc_pitch_state *s,unsigned period) {
 const int16_t *window=pitch_window_spectrum(s);
 unsigned step=bin_step(period),L=period/512;
 if(L>80)L=80;
 /* Same 0.95*pi guard used by the Codec2 analysis model. */
 if(L*51200>=period*95)L--;
 /* The low and high regions share the middle harmonic. Each power
  * range uses at most 127 bounded FFT bins before widening to 64 bits. */
 const unsigned half=L/2;
 const unsigned quarter_end=voicing_edge(L/4,step);
 const unsigned middle_start=voicing_edge(half-1,step);
 const unsigned middle_end=voicing_edge(half,step);
 const unsigned end=voicing_edge(L,step);
 const unsigned split=middle_end+(end-middle_end)/2;
 const uint64_t signal=1u+fft_band_power(s,voicing_edge(0,step),quarter_end);
 const uint64_t middle=fft_band_power(s,middle_start,middle_end);
 const uint64_t low=signal+fft_band_power(s,quarter_end,middle_start)+middle;
 const uint64_t high=1u+middle+fft_band_power(s,middle_end,split)+fft_band_power(s,split,end);
 uint64_t error=1;
 /* The first quarter of the harmonics stays below bin 77. */
 unsigned edge=step+131071;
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
/* The extra onset searches make the fixed-length correlation loops hot
 * on the radio. Unroll them in the standalone 3200 encoder. */
#if defined(__csky__) && !defined(RSVC1200_KERNELS)
#pragma GCC push_options
#pragma GCC optimize ("unroll-loops")
#endif
#include "octave_check.h"
#if defined(__csky__) && !defined(RSVC1200_KERNELS)
#pragma GCC pop_options
#endif

/* Compare repeatability at half and one third of a confirmed period. */
static unsigned check_shorter_period(rsvc_pitch_state *s,unsigned period,int *correlation)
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

/* Use a shorter window around a transition so an adjacent sound does not
 * dominate the repetition measurement for the current pitch. */
static int short_pitch_correlation(const int32_t filtered[320],unsigned center,unsigned lag)
{
 enum { radius=32 };
 const unsigned start=center-radius-lag/2;
 octave_window_sums sums={0};
 int32_t xy=0;
 for(unsigned i=start;i<start+2*radius;i+=2) {
  const int32_t a=filtered[i],b=filtered[i+lag];
  sums.x+=a;
  sums.y+=b;
  sums.xx+=a*a;
  sums.yy+=b*b;
  xy+=a*b;
 }
 /* The normalizer uses a 64-sample count. Double the 32-sample sums. */
 return octave_normalized_score((octave_window_sums){2*sums.x,2*sums.y,2*sums.xx,2*sums.yy},
                                2*xy);
}

/* Check waveform repetition at the spectral pitch candidate. */
static unsigned confirm_pitch(rsvc_pitch_state *s,unsigned period,unsigned center,int *correlation)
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
 if(best_score>=min_correlation && voicing(s,best_lag*256)) {
  *correlation=best_score;
  return best_lag*256;
 }

 /* Keep the full-window requirement for low pitches, whose longer cycles
  * cannot be reliably compared in the short window. */
 enum { max_short_lag=80, later_center_offset=24, center_threshold=640, later_threshold=704 };
 if(lag>max_short_lag)return 0;
 const int centered=short_pitch_correlation(s->input,center,lag);
 const int later=short_pitch_correlation(s->input,center+later_center_offset,lag);
 if((centered<center_threshold && later<later_threshold) || !voicing(s,period))
  return 0;
 *correlation=centered>later?centered:later;
 return period;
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

static bool weak_low_pitch(const rsvc_pitch_state *s,unsigned period,int correlation)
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

#ifndef RSVC1200_KERNELS
/* A squared-envelope peak can identify a long multiple during a voiced
 * onset. Look for a shorter period with strong time and spectral support. */
#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static unsigned check_onset_period(rsvc_pitch_state *s,unsigned period)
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
static unsigned check_high_onset(rsvc_pitch_state *s,unsigned period,int correlation)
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
static unsigned recover_bass_period(rsvc_pitch_state *s,unsigned period,int *correlation)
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
static unsigned recover_bass_voicing(const rsvc_pitch_state *s,int *correlation)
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
static bool weak_bass_candidate(const rsvc_pitch_state *s,unsigned period,int correlation)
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
static bool recover_low_band(const rsvc_pitch_state *s,unsigned period,unsigned prior,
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
#endif

RSVC_PITCH_API M17_TX_HOT rsvc_pitch_estimate rsvc_pitch_analyze(rsvc_pitch_state *s,
                                                               rsvc_pitch_timing timing)
{
 rsvc_pitch_estimate estimate;
 int *voiced=&estimate.voicing;
 int32_t *input=s->input,*re=s->re,*im=s->im;
 uint32_t *power=s->power;
 unsigned initial=pitch_estimate(s);
 s->fit_period=0;
 enum { envelope_center=160, radius=lpc12_pitch_window_size/2, low_pitch_period=96*256 };
 /* A single-rate build can select the short-window center at compile time. */
#if defined(RSVC_RATE) && RSVC_RATE == 600
 (void)timing;
 const unsigned short_center=envelope_center;
#elif defined(RSVC_RATE) || defined(RSVC1200_KERNELS)
 (void)timing;
 const unsigned short_center=lpc12_pitch_window_center;
#else
 const unsigned short_center=timing==RSVC_PITCH_AT_LPC_HOP ? lpc12_pitch_window_center : envelope_center;
#endif
 unsigned center=envelope_center;
 if(initial>low_pitch_period) {
  /* The longer window gives bass voices another part of a pitch cycle.
   * Use the same template as that window for both voicing fits. */
  s->pitch_spectrum=c2_window_spectrum;
  memset(input+140,0,(373-140)*sizeof *input);
  for(unsigned j=21;j<300;j++)
   input[(512+j-160)&511u]=((int32_t)s->speech[j]*c2_window[j])>>15;
 } else {
  center=short_center;
  s->pitch_spectrum=lpc12_pitch_spectrum;
  memset(input+lpc12_pitch_window_size-radius,0,(512-lpc12_pitch_window_size)*sizeof *input);
  for(unsigned j=0;j<lpc12_pitch_window_size;j++) {
   const unsigned bin=(512+j-radius)&511u;
   const int32_t sample=s->speech[center-radius+j];
   input[bin]=sample*lpc12_pitch_window[j]>>15;
  }
 }
 rsvc_fft(input,re,im);
 uint32_t peak=1;for(unsigned j=0;j<257;j++){
  uint32_t a=re[j]<0?0u-(uint32_t)re[j]:(uint32_t)re[j],b=im[j]<0?0u-(uint32_t)im[j]:(uint32_t)im[j];peak|=a|b;}
 int shift=20-__builtin_clz(peak);if(shift<0)shift=0;
#if defined(RSVC_RATE) && RSVC_RATE == 3200
 uint32_t *even_sum=(uint32_t *)(s->input+320);
 uint32_t cumulative=0;
 even_sum[0]=0;
 for(unsigned j=0;j<256;j+=2) {
  const int32_t ar=re[j]>>shift,ai=im[j]>>shift,br=re[j+1]>>shift,bi=im[j+1]>>shift;
  re[j]=ar;im[j]=ai;re[j+1]=br;im[j+1]=bi;
  const uint32_t first=(uint32_t)(ar*ar+ai*ai);
  const uint32_t second=(uint32_t)(br*br+bi*bi);
  power[j]=first;power[j+1]=second;
  cumulative+=first+second;
  even_sum[j/2+1]=cumulative;
 }
 re[256]>>=shift;im[256]>>=shift;
 power[256]=(uint32_t)(re[256]*re[256]+im[256]*im[256]);
#else
 for(unsigned j=0;j<257;j++){re[j]>>=shift;im[j]>>=shift;power[j]=(uint32_t)(re[j]*re[j]+im[j]*im[j]);}
#endif
 unsigned period=refine_pitch(power,initial);
 *voiced=voicing(s,period);
#ifdef RSVC1200_KERNELS
 /* In 1200, a single analysis step already covers 20 ms. */
 const bool can_recover=octave_can_recover(s->previous_voiced_period) && s->unvoiced_pitch_halves<=1;
#else
 const bool can_recover=octave_can_recover(s->previous_voiced_period);
 const bool bass_history=s->previous_voiced_period>80*256 && s->previous_voiced_period<=160*256 &&
                         s->unvoiced_pitch_halves<=2;
#endif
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
#ifndef RSVC1200_KERNELS
           || bass_history
#endif
 ) {
  octave_filter_speech(s->speech, input);
 }
 int correlation=0;
 if(*voiced) {
  const unsigned confirmed=confirm_pitch(s,period,center,&correlation);
  if(confirmed)period=check_shorter_period(s,confirmed,&correlation);
  else *voiced=0;
  if(*voiced&&weak_low_pitch(s,period,correlation))
   *voiced = 0;
 }
#ifndef RSVC1200_KERNELS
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
#endif
 if(can_recover) {
#ifdef RSVC1200_KERNELS
  const unsigned recovered=octave_recover_pitch(input,s->previous_voiced_period,period,*voiced);
#else
  const unsigned recovered=octave_recover_pitch_with_ties(input,s->previous_voiced_period,period,
                                                        *voiced,!s->unvoiced_pitch_halves);
#endif
  if(recovered) {
   period=recovered;
   *voiced=pitch_recovered;
   correlation=octave_period_correlation(input,(period+128)/256);
  }
 }
#ifndef RSVC1200_KERNELS
 if(*voiced)period=recover_bass_period(s,period,&correlation);
 if(!*voiced && bass_history) {
  const unsigned recovered=recover_bass_voicing(s,&correlation);
  if(recovered){period=recovered;*voiced=1;}
 }
#endif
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
#if !defined(RSVC_RATE) || RSVC_RATE == 600
 estimate.sample=s->pitch_samples_seen-320+center;
#endif
 estimate.period_q8=period;
 return estimate;
}

RSVC_PITCH_API M17_TX_HOT unsigned rsvc_pitch_band_mask(const rsvc_pitch_state *s,unsigned period,bool low_band_only,unsigned prior)
{
 const int16_t *window=pitch_window_spectrum(s);
 const unsigned step=bin_step(period);
 const unsigned max_span=step/3;
 const unsigned tolerance=s->pitch_tolerance_q16;
 unsigned L=period/512;
 if(L*51200>=period*95)L--;
#if defined(RSVC_RATE) && RSVC_RATE == 3200
 /* A band spans at most 64 bins plus the two edge harmonics. At most
  * 92 bins with normalized components bounded by 4096 fit in a word.
  * The template projection can add only the fixed-point rounding error
  * to the residual's norm, which remains within the same word. */
 uint32_t signal[voicing_bands]={0}, error[voicing_bands]={0};
#else
 uint64_t signal[voicing_bands]={0}, error[voicing_bands]={0};
#endif
 for(unsigned m=1;m<=L;m++) {
  const unsigned center=m*step;
  const unsigned band=voicing_band(center<<7);
  if(low_band_only && band)
   break;
  const unsigned first=(center-step/2+65535)>>16;
  unsigned end=(center+step/2+65535)>>16;
  if(end>256)end=256;
  const int offset=(int)((256u<<16)-center+32768)>>16;
  const uint32_t energy=fft_band_power(s,first,end);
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
 /* Allow up to 25% unexplained energy in each band. */
 unsigned mask=0;
 for(unsigned band=0;band<voicing_bands;band++) {
#if defined(RSVC_RATE) && RSVC_RATE == 3200
  /* A strict comparison against a fraction rounds its limit up. */
  if(error[band]<(signal[band]+3u)/4u)mask|=1u<<band;
#else
  if(error[band]*4u<signal[band])mask|=1u<<band;
#endif
 }
#ifndef RSVC1200_KERNELS
 /* Allow up to 31.25% unexplained energy in the upper bands when
  * the low band supports a stable high fundamental. */
 if((mask&1u) && period<=48*256 && s->pitch_tolerance_q16<=1450) {
  for(unsigned band=1;band<voicing_bands;band++) {
#if defined(RSVC_RATE) && RSVC_RATE == 3200
   const uint32_t threshold=(signal[band]>>4)*5u+((signal[band]&15u)*5u+15u)/16u;
   if(error[band]<threshold)mask|=1u<<band;
#else
   if(error[band]*16u<signal[band]*5u)mask|=1u<<band;
#endif
  }
 }
#endif
 if(!(mask&1u) && octave_low_band_voiced(s->input,period,signal[0],error[0]))
  mask|=1u;
#ifdef RSVC1200_KERNELS
 (void)prior;
#else
 if(!(mask&1u) && recover_low_band(s,period,prior,signal[0],error[0]))mask|=1u;
#endif
 return mask;
}

