/* SPDX-License-Identifier: GPL-3.0-only */
/* Codec2 integer 512-point FFT, with Q15 twiddles and a /2 scale each stage.
 * Scratch is stack-owned, so independent codec states remain reentrant. */
#include "fixed_codec.h"
#include "fft_tables.h"
#include "wide_math.h"
#include <stdbool.h>
#include <string.h>
/* The split real transform loads these arrays in bit-reversed order. */
static void fft(int32_t *r,int32_t *im,int inverse,unsigned span,unsigned step,unsigned limit,unsigned size) {
 /* Each stage doubles the span and halves the twiddle step. All
  * butterflies using the same twiddle have disjoint inputs. */
 for(;span<=limit;span*=2,step/=2) {
  unsigned half=span/2;
  /* The first twiddle is one in both directions. */
  for(unsigned a=0;a<size;a+=span) {
   unsigned b=a+half;
   int32_t ar=r[a],ai=im[a],br=r[b],bi=im[b];
   r[a]=(ar+br+1)>>1;im[a]=(ai+bi+1)>>1;
   r[b]=(ar-br+1)>>1;im[b]=(ai-bi+1)>>1;
  }
  for(unsigned j=1,k=step;j<half;j++,k+=step) {
   int32_t c=fft_cos[k],s=inverse?-fft_sin[k]:fft_sin[k];
   for(unsigned a=j;a<size;a+=span) {
    unsigned b=a+half;
    int32_t tr=(r[b]*c-im[b]*s)>>15;
    int32_t ti=(r[b]*s+im[b]*c)>>15;
    int32_t ar=r[a],ai=im[a];
    r[a]=(ar+tr+1)>>1;im[a]=(ai+ti+1)>>1;
    r[b]=(ar-tr+1)>>1;im[b]=(ai-ti+1)>>1;
   }
  }
 }
}
/* The last stage has exactly one butterfly for each twiddle, with
 * the same rounding as an interior stage. */
static void fft_last_stage(int32_t re[256],int32_t im[256],bool inverse)
{
 const int32_t ar=re[0], ai=im[0], br=re[128], bi=im[128];
 re[0]=(ar+br+1)>>1;
 im[0]=(ai+bi+1)>>1;
 re[128]=(ar-br+1)>>1;
 im[128]=(ai-bi+1)>>1;

 for(unsigned j=1;j<128;j++) {
  const int32_t c=fft_cos[2*j];
  const int32_t s=inverse?-fft_sin[2*j]:fft_sin[2*j];
  const unsigned k=j+128;
  const int32_t real=(re[k]*c-im[k]*s)>>15;
  const int32_t imaginary=(re[k]*s+im[k]*c)>>15;
  const int32_t current_real=re[j],current_imaginary=im[j];
  re[j]=(current_real+real+1)>>1;
  im[j]=(current_imaginary+imaginary+1)>>1;
  re[k]=(current_real-real+1)>>1;
  im[k]=(current_imaginary-imaginary+1)>>1;
 }
}

#if !defined(RSVC_RATE) || RSVC_RATE != 600
/* Clenshaw evaluation of a degree-12 LPC polynomial. Q24 coefficients
 * leave room for the recurrence's worst-case 120-fold growth. This uses
 * one wide multiply per coefficient instead of separate sine/cosine sums. */
void rsvc_lpc_response(const int32_t q[13],unsigned k,int32_t *re,int32_t *im) {
 int32_t b1=q[12],b2=0,c=lpc_cos[k];
 for(unsigned j=12;j-->1;) {
  int32_t b=(int32_t)((uint32_t)q[j]+m17_smul_shift(c,b1,29)-(uint32_t)b2);
  b2=b1;b1=b;
 }
 *re=(int32_t)((uint32_t)q[0]+m17_smul_shift(c,b1,30)-(uint32_t)b2);
 *im=(int32_t)m17_smul_shift(lpc_sin[k],b1,30);
}
#endif
#if !defined(RSVC_RATE) || RSVC_RATE == 2400
/* For the 2400 postfilter, the expanded LPC taps already decay by one
 * bit per order. Evaluate that response through order eight. */
void rsvc_lpc_response_expanded(const int32_t q[13],unsigned k,int32_t *re,int32_t *im)
{
 int32_t b1=q[8],b2=0,c=lpc_cos[k];
 for(unsigned j=8;j-->1;) {
  int32_t b=(int32_t)((uint32_t)q[j]+m17_smul_shift(c,b1,29)-(uint32_t)b2);
  b2=b1;b1=b;
 }
 *re=(int32_t)((uint32_t)q[0]+m17_smul_shift(c,b1,30)-(uint32_t)b2);
 *im=(int32_t)m17_smul_shift(lpc_sin[k],b1,30);
}
#endif

/* The input exponent comes from the largest coefficient's magnitude,
 * so normalization cannot overflow. */
static inline int32_t normalize_input(int32_t x,int shift)
{
 return shift>=0?x>>shift:(int32_t)((uint32_t)x<<-shift);
}

#if !defined(RSVC_RATE) || RSVC_RATE != 600
static inline int32_t restore_ifft_output(int32_t x,unsigned shift,int32_t low,int32_t high)
{
 if(x>high)return INT32_MAX;
 if(x<low)return INT32_MIN;
 return (int32_t)((uint32_t)x<<shift);
}

static void ifft_edge(int32_t r[256],int32_t im[256],unsigned j,bool upper)
{
 unsigned b=j+128;
 int32_t tr=r[b],ti=im[b];
 if(j) {
  const int32_t c=fft_cos[2*j],s=-fft_sin[2*j];
  tr=(r[b]*c-im[b]*s)>>15;
  ti=(r[b]*s+im[b]*c)>>15;
 }
 const unsigned out=upper?b:j;
 r[out]=(r[j]+(upper?-tr:tr)+1)>>1;
 im[out]=(im[j]+(upper?-ti:ti)+1)>>1;
}

static void ifft_output(const int32_t r[256],const int32_t im[256],int32_t *out,
                        int shift,unsigned start,unsigned end)
{
 if(shift<=0) {
  for(unsigned j=start;j<end;j++) {
   out[2*j]=(r[j]*512)>>-shift;
   out[2*j+1]=(im[j]*512)>>-shift;
  }
 } else {
  const int32_t low=INT32_MIN>>shift,high=INT32_MAX>>shift;
  for(unsigned j=start;j<end;j++) {
   out[2*j]=restore_ifft_output(r[j]*512,shift,low,high);
   out[2*j+1]=restore_ifft_output(im[j]*512,shift,low,high);
  }
 }
}

#if defined(__csky__)
__attribute__((noinline,noclone))
#endif
static void inverse_fft(const int32_t *re,const int32_t *imag,int32_t *out,
                        unsigned last,bool window) {
 uint32_t peak=1;int32_t r[256],im[256];
 for(unsigned i=0;i<=last;i++) {
  uint32_t a=re[i]<0?0u-(uint32_t)re[i]:(uint32_t)re[i];
  uint32_t b=imag[i]<0?0u-(uint32_t)imag[i]:(uint32_t)imag[i];
  peak|=a|b;
 }
 int shift=17-__builtin_clz(peak);
 const bool sparse=last<128;
 int32_t dc=normalize_input(re[0],shift),nyquist=sparse?0:normalize_input(re[256],shift);
 int32_t dc_im=normalize_input(imag[0],shift),nyquist_im=sparse?0:normalize_input(imag[256],shift);
 if(sparse){memset(r,0,sizeof r);memset(im,0,sizeof im);}
 r[0]=(dc+nyquist)/2-(dc_im+nyquist_im)/2;
 im[0]=(dc_im-nyquist_im)/2+(dc-nyquist)/2;
 const unsigned middle=fft_reverse[128]>>1;
 if(!sparse) {
  r[middle]=normalize_input(re[128],shift);
  im[middle]=-normalize_input(imag[128],shift);
 }
 /* The mirrored bin has the same real midpoint and sine, with its
  * imaginary midpoint, real difference and cosine negated. Shift
  * both signs of the rotation separately to retain Q15 rounding. */
 for(unsigned k=1;k<=(sparse?last:127);k++) {
  unsigned b=256-k;
  int32_t ar=normalize_input(re[k],shift),ai=normalize_input(imag[k],shift);
  int32_t br=sparse?0:normalize_input(re[b],shift),bi=sparse?0:normalize_input(imag[b],shift);
  int32_t er=(ar+br)/2,ei=(ai-bi)/2,dr=(ar-br)/2,di=(ai+bi)/2;
  int32_t c=fft_cos[k],s=fft_sin[k];
  int32_t ore=(dr*c+di*s)>>15,rotation=di*c-dr*s;
  unsigned a_rev=fft_reverse[k]>>1,b_rev=fft_reverse[b]>>1;
  r[a_rev]=er-(rotation>>15);im[a_rev]=ei+ore;
  r[b_rev]=er-((-rotation)>>15);im[b_rev]=ore-ei;
 }
 if(window) {
  fft(r,im,1,2,256,128,256);
  /* Only the first and last 80 real samples reach the overlap-add.
   * Their final butterflies use one output each. */
  for(unsigned j=0;j<40;j++)ifft_edge(r,im,j,false);
  for(unsigned j=88;j<128;j++)ifft_edge(r,im,j,true);
  ifft_output(r,im,out,shift,0,40);
  ifft_output(r,im,out,shift,216,256);
 } else {
  fft(r,im,1,2,256,128,256);
  fft_last_stage(r,im,true);
  ifft_output(r,im,out,shift,0,256);
 }
}

void rsvc_ifft(const int32_t *re,const int32_t *imag,int32_t *out) {
 inverse_fft(re,imag,out,256,false);
}
void rsvc_ifft_harmonics(const int32_t *re,const int32_t *imag,int32_t *out,unsigned last) {
 inverse_fft(re,imag,out,last,false);
}

/* The periodic source is a single bandlimited cycle in harmonic-number
 * space. The codec never supplies harmonic 128 or higher. */
void rsvc_ifft_harmonics256(const int32_t *real,const int32_t *imag,int32_t *out,unsigned last)
{
 int32_t r[128]={0},i[128]={0};
 uint32_t peak=1;
 for(unsigned k=1;k<=last;k++) {
  const uint32_t a=real[k]<0?0u-(uint32_t)real[k]:(uint32_t)real[k];
  const uint32_t b=imag[k]<0?0u-(uint32_t)imag[k]:(uint32_t)imag[k];
  peak|=a|b;
 }
 const int shift=17-__builtin_clz(peak);
 if(last>=64) {
  r[1]=normalize_input(real[64],shift);
  i[1]=-normalize_input(imag[64],shift);
 }
 for(unsigned k=1;k<64&&k<=last;k++) {
  const unsigned b=128-k;
  const int32_t ar=normalize_input(real[k],shift),ai=normalize_input(imag[k],shift);
  const int32_t br=b<=last?normalize_input(real[b],shift):0;
  const int32_t bi=b<=last?normalize_input(imag[b],shift):0;
  const int32_t er=(ar+br)/2,ei=(ai-bi)/2,dr=(ar-br)/2,di=(ai+bi)/2;
  const int32_t c=fft_cos[2*k],s=fft_sin[2*k];
  const int32_t ore=(dr*c+di*s)>>15,rotation=di*c-dr*s;
  const unsigned a_rev=fft_reverse[k]>>2,b_rev=fft_reverse[b]>>2;
  r[a_rev]=er-(rotation>>15);i[a_rev]=ei+ore;
  r[b_rev]=er-((-rotation)>>15);i[b_rev]=ore-ei;
 }
 fft(r,i,1,2,256,128,128);
 if(shift<=0) {
  for(unsigned j=0;j<128;j++) {
   out[2*j]=(r[j]*256)>>-shift;
   out[2*j+1]=(i[j]*256)>>-shift;
  }
 } else {
  const int32_t low=INT32_MIN>>shift,high=INT32_MAX>>shift;
  for(unsigned j=0;j<128;j++) {
   out[2*j]=restore_ifft_output(r[j]*256,shift,low,high);
   out[2*j+1]=restore_ifft_output(i[j]*256,shift,low,high);
  }
 }
}
void rsvc_ifft_window(const int32_t *re,const int32_t *imag,int32_t *out) {
 inverse_fft(re,imag,out,256,true);
}
#endif

/* OR-ing the magnitudes preserves the highest set bit for normalization. */
/* Returns a block exponent: spectrum = result * 2^(return value).
 * Normalize only once at the boundary; all butterflies stay integer. */
#if defined(__csky__)
__attribute__((section(".m17_hot")))
#endif
static int forward_fft(const int32_t *in,int32_t *re,int32_t *imag,unsigned length) {
 uint32_t peak=1;int32_t r[256],im[256];
 for(unsigned j=0;j<length;j++){uint32_t a=in[j]<0?0u-(uint32_t)in[j]:(uint32_t)in[j];peak|=a;}
 int shift=17-__builtin_clz(peak);
 if(length==64) {
  /* Bit reversal puts the 32 complex inputs eight places apart. The
   * first three stages only copy and round each input into those eight
   * slots. Rounding up at each stage equals rounding up once by eight. */
  for(unsigned j=0;j<32;j++){
   const unsigned at=fft_reverse[j]>>1;
   const int32_t a=(normalize_input(in[2*j],shift)+7)>>3;
   const int32_t b=(normalize_input(in[2*j+1],shift)+7)>>3;
   for(unsigned i=0;i<8;i++){r[at+i]=a;im[at+i]=b;}
  }
  fft(r,im,0,16,32,128,256);
 } else {
  /* These input pairs land next to each other after bit reversal.
   * Run their unity-twiddle butterflies as part of the load. */
  for(unsigned j=0;j<128;j++) {
   const unsigned at=fft_reverse[j]>>1;
   const int32_t ar=normalize_input(in[2*j],shift);
   const int32_t ai=normalize_input(in[2*j+1],shift);
   const int32_t br=normalize_input(in[2*j+256],shift);
   const int32_t bi=normalize_input(in[2*j+257],shift);
   r[at]=(ar+br+1)>>1;im[at]=(ai+bi+1)>>1;
   r[at+1]=(ar-br+1)>>1;im[at+1]=(ai-bi+1)>>1;
  }
  fft(r,im,0,4,128,128,256);
 }
 fft_last_stage(r,im,false);
 re[0]=r[0]+im[0];imag[0]=0;
 re[256]=r[0]-im[0];imag[256]=0;
 re[128]=r[128];imag[128]=-im[128];
 /* Share the Q15 products for mirrored bins, rounding the real rotation
  * separately for each sign. */
 for(unsigned k=1;k<128;k++) {
  const unsigned b=256-k;
  const int32_t er=(r[k]+r[b])/2,ei=(im[k]-im[b])/2;
  const int32_t ore=(im[k]+im[b])/2,oi=(r[b]-r[k])/2;
  const int32_t c=fft_cos[k],s=fft_sin[k];
  const int32_t rotation=ore*c-oi*s;
  const int32_t imag_rotation=(ore*s+oi*c)>>15;
  re[k]=er+(rotation>>15);
  re[b]=er+((-rotation)>>15);
  imag[k]=imag_rotation+ei;
  imag[b]=imag_rotation-ei;
 }
 return shift+8;
}

int rsvc_fft(const int32_t *in,int32_t *re,int32_t *imag)
{
 return forward_fft(in,re,imag,512);
}

int rsvc_fft64(const int32_t *in,int32_t *re,int32_t *imag)
{
 return forward_fft(in,re,imag,64);
}

/* Evaluate the 13 real taps at even bins of the 512-point spectrum. */
#if !defined(RSVC_RATE) || RSVC_RATE == 3200
static inline int32_t lpc_grid_multiply(int32_t value, int32_t twiddle)
{
 /* The two factors stay below 2^28 and 2^15 in magnitude. */
 return ((value>>16)*twiddle)*2+(((int32_t)(uint16_t)value*twiddle)>>15);
}

void rsvc_lpc_response_grid(const int32_t taps[13], int32_t real[129], int32_t imag[129])
{
 int32_t r[128],i[128];
 /* In the first four stages of the 128-point packed transform, each
  * 16-slot block has a single nonzero input at its first position. */
 for(unsigned group=0;group<8;group++) {
  const unsigned at=fft_reverse[group]>>2;
  const int32_t a=group<7?taps[2*group]:0;
  const int32_t b=group<6?taps[2*group+1]:0;
  for(unsigned j=at;j<at+16;j++) {r[j]=a;i[j]=b;}
 }
 for(unsigned span=32,step=16;span<=128;span*=2,step/=2) {
  const unsigned half=span/2;
  for(unsigned a=0;a<128;a+=span) {
   const unsigned b=a+half;
   const int32_t ar=r[a],ai=i[a],br=r[b],bi=i[b];
   r[a]=ar+br;i[a]=ai+bi;r[b]=ar-br;i[b]=ai-bi;
  }
  for(unsigned j=1,k=step;j<half;j++,k+=step) {
   const int32_t c=fft_cos[k],s=fft_sin[k];
   for(unsigned a=j;a<128;a+=span) {
    const unsigned b=a+half;
    const int32_t tr=(lpc_grid_multiply(r[b],c))-(lpc_grid_multiply(i[b],s));
    const int32_t ti=(lpc_grid_multiply(r[b],s))+(lpc_grid_multiply(i[b],c));
    const int32_t ar=r[a],ai=i[a];
    r[a]=ar+tr;i[a]=ai+ti;r[b]=ar-tr;i[b]=ai-ti;
   }
  }
 }
 real[0]=r[0]+i[0];imag[0]=0;
 real[128]=r[0]-i[0];imag[128]=0;
 real[64]=r[64];imag[64]=-i[64];
 for(unsigned k=1;k<64;k++) {
  const unsigned mirror=128-k;
  const int32_t even_real=(r[k]+r[mirror])/2,even_imag=(i[k]-i[mirror])/2;
  const int32_t odd_real=(i[k]+i[mirror])/2,odd_imag=(r[mirror]-r[k])/2;
  const int32_t c=fft_cos[2*k],s=fft_sin[2*k];
  const int32_t tr=(lpc_grid_multiply(odd_real,c))-(lpc_grid_multiply(odd_imag,s));
  const int32_t ti=(lpc_grid_multiply(odd_real,s))+(lpc_grid_multiply(odd_imag,c));
  real[k]=even_real+tr;imag[k]=even_imag+ti;
  real[mirror]=even_real-tr;imag[mirror]=ti-even_imag;
 }
}
#endif
