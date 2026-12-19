/* Short report search: compare a raw reading against padded word,
   prefix or suffix hypotheses using AVX2 equality and population counts.
   Length is at most 64. 254=wildcard, 26=observed erasure, 253=padding.
   Values are only for screening. The original letters never change. */
#include <stdint.h>
#include <immintrin.h>
#include <string.h>
typedef uint8_t U;
typedef int32_t I;
typedef int16_t S;
static inline int md(int v){return v>=26?v-26:v;}
static inline int agreements(__m256i lo,__m256i hi,const U *ptr){
    __m256i a=_mm256_loadu_si256((const __m256i*)ptr);
    __m256i b=_mm256_loadu_si256((const __m256i*)(ptr+32));
    unsigned l=_mm256_movemask_epi8(_mm256_cmpeq_epi8(lo,a));
    unsigned h=_mm256_movemask_epi8(_mm256_cmpeq_epi8(hi,b));
    return __builtin_popcount(l)+__builtin_popcount(h);
}
/* ids is one normalized path per setting. 'lanes' is the number of
   independent terminal boards to compare for the same physical setting. */
__declspec(dllexport) void term_search(int count,int lanes,int n,int groups,
    const I *ids,const U *raw,const U *steps,const U *base,const U *ct,
    const U *phrases,const S *penalty,const I *ends,S *out,U *times){
    if(n>64||n<1||groups<1)return;
    for(int k=0;k<count;k++){
        int id=ids[k],h=id/17576,l=id/676%26,m=id/26%26,r=id%26;
        const U *sta=steps+h*n,*rot[64];
        for(int i=0;i<n;i++){
            r=md(r+1);
            int row=(md(l+(sta[i]>>4))*26+md(m+(sta[i]&15)))*26+r;
            rot[i]=base+row*26;
        }
        for(int t=0;t<lanes;t++,raw+=32,out+=groups,times++){
            const U *pl=raw+4;
            *times=1;
            for(int j=1;j<=t;j++)if(!memcmp(pl,pl-32*j,26)){
                int root=j;
                for(int b=j+1;b<=t;b++)if(!memcmp(pl,pl-32*b,26))root=b;
                times[-root]++;*times=0;break;
            }
            if(!*times){for(int g=0;g<groups;g++)out[g]=-30000;continue;}
            U s[64];memset(s,253,64);
            for(int i=0;i<n;i++){
                int a=ct[i];s[i]=(a==26)?26:pl[rot[i][pl[a]]];
            }
            __m256i lo=_mm256_loadu_si256((const __m256i*)s);
            __m256i hi=_mm256_loadu_si256((const __m256i*)(s+32));
            int j=0;
            for(int g=0;g<groups;g++){
                int best=-30000;
                for(;j<ends[g];j++){
                    int v=agreements(lo,hi,phrases+j*64)*8-penalty[j];
                    best=v>best?v:best;
                }
                out[g]=best;
            }
        }
    }
}

