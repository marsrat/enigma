/* The same two-unlocated-deletion model as dtrial.c, with a proposed
 * start and the corresponding encrypted three-character indicator.
 * Header rotor rows follow all n+2 possible letter positions. */
#include "dtrial.c"
static inline int hit(const U *p,const U *h,const U *e){
    int score=0;
    for(int i=0;i<3;i++)score+=h[26*i+p[e[i]]]==p[e[i+3]];
    return score;
}
__declspec(dllexport) void jd(const U *ct,const U *r,int n,const U *ng,
  int it,int reps,float temp,float end,W seed,int mu,int bonus,int period,I *scs,U *out){
    const U *e=ct+n,*h=r+26*(n+2);
    for(int round=0;round<reps;round++,out+=26){
        W rng=seed+0xd1b54a35u*round;
        rng=(rng^(rng>>16))*0x7FEB352Du;rng=(rng^(rng>>15))*0x846CA68Bu;rng^=rng>>16;
        rng=rng?rng:1;
        int pairs=0;U p[26];for(int i=0;i<26;i++)p[i]=i;
        int cur=val(ct,r,p,n,ng,mu);int last=hit(p,h,e);
        float t=temp,d=(end-t)/it;
        for(int k=0;k<it;k++,t+=d){
            rng=next(rng);
            int a=((rng&65535)*26)>>16,b=((rng>>16)*25)>>16;b+=b>=a;
            if(period&&!(k%period)){
                int j=((rng>>16)*3)>>16,u=e[j],v=e[j+3];
                if(rng&4){a=h[j*26+p[u]];b=v;}else{a=u;b=h[j*26+p[v]];}
                if(a==b)b=p[a];
                if(a==b||p[a]==b){
                    rng=next(rng);a=((rng&65535)*26)>>16;b=((rng>>16)*25)>>16;b+=b>=a;
                }
            }
            int x=p[a],y=p[b];rng=next(rng);
            int joined=(x==b),both=(x!=a&&y!=b&&!joined);
            int reconnect=both&&(rng&1);
            int np=pairs+1-(x!=a)-(y!=b)+reconnect;
            if(np>10)continue;
            p[x]=reconnect?y:x;p[y]=reconnect?x:y;
            p[a]=joined?a:b;p[b]=joined?b:a;
            int sc=val(ct,r,p,n,ng,mu),hs=hit(p,h,e);
            int delta=sc-cur+bonus*(hs-last);
            float u=(rng>>8)*(1.0f/16777216.0f);
            if(delta>=0||u<expf(delta/fmaxf(0.03f,t))){cur=sc;pairs=np;last=hs;}
            else{p[a]=x;p[x]=a;p[b]=y;p[y]=b;}
        }
        memcpy(out,p,26);scs[round]=cur+100000*last;
    }
}
