/* Pilot experiments for directed plugboard proposals.
 * The choice of a position is optionally biased towards a weak trigram.
 * A proposed desired letter at that position can be implemented by
 * modifying the input or the output lead. Standard moves remain mixed in.
 * A non-symmetric proposal is an optimizer only, not a posterior sampler. */
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint8_t U;typedef uint32_t W;typedef int32_t I;
static inline W next(W a){a^=a<<13;a^=a>>17;return a^(a<<5);}
static inline int tr(const U *ng,int a,int b,int c){return ng[(a*26+b)*26+c];}
static inline int total(const U *ct,const U *r,const U *p,int n,const U *t,U *plain){
    int b=0,c=0,sc=0,known=0;
    for(int j=0;j<n;j++){
        if(ct[j]==26){plain[j]=26;known=0;continue;}
        int a=b;b=c;
        c=plain[j]=p[r[26*j+p[ct[j]]]];
        known++;
        if(known==2)sc+=t[17576+26*b+c];
        if(known>=3)sc+=tr(t,a,b,c);
    }
    return sc;
}
static inline int local(const U *t,const U *p,int i,int c){
    return tr(t,p[i-2],p[i-1],c)+tr(t,p[i-1],c,p[i+1])+tr(t,c,p[i+1],p[i+2]);
}
static inline int pick(W v,int cap){return (int)(((v>>16)*cap)>>16);}
__declspec(dllexport) void guide(const U *ct,const U *r,int n,const U *ng,
  int it,int reps,float temp,float end,W seed,int mode,I *scs,U *out){
    int possible[256],ns=0;
    int need=5+((mode&128)?((mode&1024)?7:3):0);
    for(int j=0;j+need<=n;j++){
        int ok=1;for(int h=j;h<j+need;h++)ok&=ct[h]!=26;
        if(ok)possible[ns++]=j+2;
    }
    if(!ns||n>255)return;
    for(int round=0;round<reps;round++,out+=26){
        W rng=seed+0xd1b54a35u*round;
        rng=(rng^(rng>>16))*0x7FEB352Du;rng=(rng^(rng>>15))*0x846CA68Bu;rng^=rng>>16;
        rng=rng?rng:1;
        int pairs=0;U p[26];for(int i=0;i<26;i++)p[i]=i;
        U buf[2][256];int slot=0;
        int cur=total(ct,r,p,n,ng,buf[0]);float t=temp,d=(end-t)/it;
        for(int k=0;k<it;k++,t+=d){
            rng=next(rng);
            int a=((rng&65535)*26)>>16,b=((rng>>16)*25)>>16;b+=b>=a;
            int special=mode&7;
            if(special && ((mode&8192)?(k&3):(((rng&3)!=0 && !(mode&8)) || ((rng&3)==0 && (mode&8))))){
                const U *s=buf[slot];
                int span=(mode&1024)?7:3;
                int i=possible[pick(rng=next(rng),ns)];
                if(mode&2){
                    int worst=local(ng,s,i,s[i]);
                    int origin=i;
                    int tries=span;
                    for(int j=0;j<tries;j++){
                        int ix=(mode&128)?origin+1+j:possible[pick(rng=next(rng),ns)],u=local(ng,s,ix,s[ix]);
                        if(u<worst){worst=u;i=ix;}
                    }
                }
                int v=pick(rng=next(rng),26);
                if(mode&4){
                    int best=local(ng,s,i,v);
                    int tries=(mode&2048)?7:((mode&4096)?15:3);
                    for(int j=0;j<tries;j++){
                        int y=pick(rng=next(rng),26),f=local(ng,s,i,y);
                        if((mode&256)&&(ct[i]==y||s[i]==y))f=-1;
                        if(f>best){best=f;v=y;}
                    }
                }
                if(rng&4){a=p[s[i]];b=v;}
                else {a=ct[i];b=r[i*26+p[v]];}
                if(mode&8192){rng=next(rng);if(a==b){b=pick(rng,25);b+=b>=a;}}
                else if(a==b){b=pick(rng=next(rng),25);b+=b>=a;}
            }
            int x=p[a],y=p[b];rng=next(rng);
            int joined=(x==b),both=(x!=a&&y!=b&&!joined);
            int reconnect=both&&((rng&1)||((mode&16)&&(rng&2)));
            int np=pairs+1-(x!=a)-(y!=b)+reconnect;
            if(np>10)continue;
            p[x]=reconnect?y:x;p[y]=reconnect?x:y;
            p[a]=joined?a:b;p[b]=joined?b:a;
            int sc=total(ct,r,p,n,ng,buf[slot^1]);
            float u=(rng>>8)*(1.0f/16777216.0f);
            float heat=t;
            if(mode&32)heat=t<temp*.26f?t*1.5f:(temp*.39f+(t-temp*.26f)*.52f);
            if(mode&64)heat=(k<it/3)?temp*(1.f-(float)k/(it/3))*.6f+temp*.38f:temp*.79f*(float)(it-k)/(it-it/3);
            if(mode&512)heat=(k<it*3/4)?(.95f-.40f*k/it)*temp:2.60f*temp*(it-k)/it;
            if(sc>=cur||u<expf((sc-cur)/fmaxf(0.03f,heat))){cur=sc;pairs=np;slot^=1;}
            else{p[a]=x;p[x]=a;p[b]=y;p[y]=b;}
        }
        memcpy(out,p,26);scs[round]=cur;
    }
}
