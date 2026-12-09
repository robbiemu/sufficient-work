#include <stddef.h>
#include <stdint.h>
#if defined(__ARM_FEATURE_CRYPTO)
#include <arm_neon.h>
static inline uint32_t fmul(uint32_t a,uint32_t b) {
    uint64_t p=vgetq_lane_u64(vreinterpretq_u64_p128(vmull_p64(a,b)),0),h=p>>32;
    uint64_t c=h^(h<<2)^(h<<3)^(h<<7),l=c>>32;
    return (uint32_t)(p^c^l^(l<<2)^(l<<3)^(l<<7));
}
#else
static inline uint32_t fmul(uint32_t a,uint32_t b) {
    uint32_t p=0;
    for(int i=0;i<32;i++) {if(b&1)p^=a; b>>=1; uint32_t top=a>>31; a<<=1;if(top)a^=UINT32_C(0x8d);}
    return p;
}
#endif
void gen(const uint32_t *coef, uint32_t first, int n, int8_t *out, uint32_t *dith) {
  for(int i=0;i<n;i++)for(int l=0;l<66;l++){
    const uint32_t *c=coef+l*12;
    uint32_t z=c[11];
    for(int r=10;r>=0;r--)z=fmul(z,first+(uint32_t)i)^c[r];
    if(l>=64){dith[i*2+l-64]=z;continue;}
    for(int j=0;j<2;j++){
      int f=0;
      for(int t=0;t<4;t++){
        uint32_t d=z&7;z>>=3;
        f+=(d==0)-(d==1);
      }
      out[i*128+2*l+j]=(int8_t)f;
    }
  }
}
