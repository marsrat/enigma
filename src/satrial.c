/* CPU trials on known positives and independent random controls. The
 * default proposal and reject logic are the same as the GPU kernels.
 * One call operates on a single known sequence of scrambler rows. */
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef unsigned char U;
typedef unsigned int W;
typedef int32_t I;
static inline W next(W a){a^=a<<13;a^=a>>17;return a^(a<<5);}
static inline int eval(const U *ct,const U *r,const U *p,int n,const U *t){
    int c,a,b=0,sc=0;
    for(int j=0;j<n;j++,r+=26){
        c=p[r[p[ct[j]]]];
        sc+=t[j==1?17576+26*b+c:j?676*a+26*b+c:0];
        a=b;b=c;
    }
    return sc-t[0];
}
__declspec(dllexport) void anneal(const U *ct,const U *r,int n,const U *t,
  int iter,int reps,float temp,float endtemp,W seed,int mode,I *scs,U *out){
    for(int round=0;round<reps;round++,out+=26){
        W rng=seed+0xd1b54a35u*round;
        rng=(rng^(rng>>16))*0x7FEB352Du; rng=(rng^(rng>>15))*0x846CA68Bu; rng^=rng>>16;
        rng=rng?rng:1;
        int pairs=0;U pb[26];for(int i=0;i<26;i++)pb[i]=i;
        if(mode&1){
            U s[26];memcpy(s,pb,26);
            pairs=10;
            for(int k=0;k<20;k++){
                rng=next(rng);int j=k+(rng>>16)*(26-k)/65536;
                U b=s[j];s[j]=s[k];s[k]=b;
                if(k&1){pb[b]=s[k-1];pb[s[k-1]]=b;}
            }
        }
        int cur=eval(ct,r,pb,n,t);float aT=temp,bT=endtemp,dT=(bT-aT)/iter;
        int best=cur;memcpy(out,pb,26);
        for(int k=0;k<iter;k++,aT+=dT){
            rng=next(rng);
            int a=((rng&65535)*26)>>16, b=((rng>>16)*25)>>16;
            b+=b>=a;
            int x=pb[a], y=pb[b];
            rng=next(rng);
            int joined=(x==b),both=(x!=a && y!=b && !joined);
            int reconnect=(both && ((rng&1) || (mode&2)));
            int np=pairs+1-(x!=a)-(y!=b)+reconnect;
            if(np>10 || ((mode&2)&&np<10))continue;
            pb[x]=reconnect?y:x;pb[y]=reconnect?x:y;
            pb[a]=joined?a:b;pb[b]=joined?b:a;
            int sc=eval(ct,r,pb,n,t);
            float u=(rng>>8)*(1.0f/16777216.0f);
            float heat=(mode&8)?temp*(1.0f-(float)k/iter)*(1.0f-(float)k/iter):aT;
            int accept=sc>=cur || u<expf((sc-cur)/fmaxf(0.03f,heat));
            if(accept){
                cur=sc;pairs=np;
                if(cur>best){best=cur;memcpy(out,pb,26);}
            }else{pb[a]=x;pb[x]=a;pb[b]=y;pb[y]=b;}
        }
        if(!(mode&4)){memcpy(out,pb,26);best=cur;}
        scs[round]=best;
    }
}
