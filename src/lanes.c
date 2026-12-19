/* The annealer writes every terminal board. At each candidate rotor path
 * use the intersection of two left-ring masks to check the three indicator
 * equations for every lane, independently of its language score.
 * Return multiplicities and mark subsequent exact duplicates. */
#include <stdint.h>
#include <string.h>
typedef uint8_t U;
typedef int32_t I;
typedef uint32_t W;
static inline int sub(int x,int y){int d=x-y;return d<0?d+26:d;}
static inline int md(int x){return x>=26?x-26:x;}
__declspec(dllexport) void lanefit(int start,int count,int reps,const U *raw,
        const I *offset,const U *members,const W *mask,const U *first,
        const U *g,I *out){
    for(int h=0;h<count;h++,raw+=32*reps,out+=2*reps){
        int id=start+h,ix=id/17576,l=id/676%26,m=id/26%26,r=id%26;
        for(int k=0;k<reps;k++){
            const U *b=raw+32*k+4;
            int copies=1;
            for(int j=0;j<k;j++){
                const U *p=raw+j*32+4;
                if(memcmp(b,p,26)==0){out[2*j+1]++;copies=0;break;}
            }
            out[k*2]=0;out[k*2+1]=copies;
        }
        for(int i=offset[ix];i<offset[ix+1];i++){
            const U *h4=members+i*4;
            int mid=h4[0],fast=h4[1];
            if(mid==g[10]||fast==g[11])continue;
            int rm=md(sub(mid,m)+h4[3]),rr=sub(fast,r);
            int rmr=26*rm+rr;
            const W *q=mask+rmr*2*676;
            const U *a=first+rmr*676;
            int left=sub(l,h4[2]);
            for(int k=0;k<reps;k++){
                if(!out[2*k+1])continue;
                const U *p=raw+32*k+4;
                W ok=q[p[g[10]]*26+p[mid]]&q[676+p[g[11]]*26+p[fast]];
                while(ok){
                    int rl=__builtin_ctz(ok);ok&=ok-1;
                    if(a[26*rl+p[g[9]]]==p[md(left+rl)])out[2*k]++;
                }
            }
        }
    }
}
