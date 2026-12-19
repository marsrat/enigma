/* Comparison on known keys for second-order board moves in a
 * three-state alignment objective. The data are explicitly incomplete.
 * x0...x2 account for all shifts up to 2, g1/g2 for interrupted contexts. */
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned char U;typedef uint32_t W;typedef int32_t I;
static inline W next(W a){a^=a<<13;a^=a>>17;return a^(a<<5);}
static inline int hi(int a,int b){return a>b?a:b;}
static inline int val(const U *ct,const U *r,const U *p,int n,const U *ng,int mu){
    int z0=0,z1=0,z2=0,g1=0,g2=0;
    int a0=0,b0=0,a1=0,b1=0,a2=0,b2=0,avail=0;
    for(int i=0;i<n;i++,r+=26){
        int t0=0,t1=0,t2=0;
        if(ct[i]==26)avail=0;
        else{
            int x=p[ct[i]];
            int c0=p[r[x]],c1=p[r[26+x]],c2=p[r[52+x]];
            if(++avail>=3){
                t0=ng[a0*676+b0*26+c0]-mu;
                t1=ng[a1*676+b1*26+c1]-mu;
                t2=ng[a2*676+b2*26+c2]-mu;
            }
            a0=b0;b0=c0;a1=b1;b1=c1;a2=b2;b2=c2;
        }
        if(i>=2){
            int h=hi(z0,hi(z1,g1));z2=hi(z2+t2,g2);z1=hi(z1+t1,g1);
            g1=z0;g2=h;z0+=t0;
        }
    }
    return (n-2)*mu+hi(z0,hi(hi(z1,z2),hi(g1,g2)));
}
__declspec(dllexport) void danneal(const U *ct,const U *r,int n,const U *ng,
  int it,int reps,float temp,float end,W seed,int mu,I *scs,U *out){
    for(int round=0;round<reps;round++,out+=26){
        W rng=seed+0xd1b54a35u*round;
        rng=(rng^(rng>>16))*0x7FEB352Du;rng=(rng^(rng>>15))*0x846CA68Bu;rng^=rng>>16;
        rng=rng?rng:1;
        int pairs=0;U p[26];for(int i=0;i<26;i++)p[i]=i;
        int cur=val(ct,r,p,n,ng,mu);float t=temp,d=(end-t)/it;
        for(int k=0;k<it;k++,t+=d){
            rng=next(rng);
            int a=((rng&65535)*26)>>16,b=((rng>>16)*25)>>16;b+=b>=a;
            int x=p[a],y=p[b];rng=next(rng);
            int joined=(x==b),both=(x!=a&&y!=b&&!joined);
            int reconnect=both&&(rng&1);
            int np=pairs+1-(x!=a)-(y!=b)+reconnect;
            if(np>10)continue;
            p[x]=reconnect?y:x;p[y]=reconnect?x:y;
            p[a]=joined?a:b;p[b]=joined?b:a;
            int sc=val(ct,r,p,n,ng,mu);
            float u=(rng>>8)*(1.0f/16777216.0f);
            if(sc>=cur||u<expf((sc-cur)/fmaxf(0.03f,t))){cur=sc;pairs=np;}
            else{p[a]=x;p[x]=a;p[b]=y;p[y]=b;}
        }
        memcpy(out,p,26);scs[round]=cur;
    }
}
