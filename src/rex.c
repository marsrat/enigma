/* Experiments in replica exchange and shared plug guesses.
 * A capsule, indexed by lane, holds a board and its current plaintext.
 * On acceptance the new plaintext replaces the old by flipping a bit.
 * The swap test uses the pre-swap temperatures and scores.
 * This is an optimizer. The biased guided proposals are asymmetric. */
#include "gtrial.c"
typedef struct { U p[26],pt[2][256]; I score,slot,pairs; } State;
static inline void update(State *st,W *seed,float heat,const U *ct,const U *r,int n,
    const U *ng,int mode,int fix,int k,int it,const State *other){
    W rng=next(*seed);
    int a=((rng&65535)*26)>>16,b=((rng>>16)*25)>>16;b+=b>=a;
    U *p=st->p;
    if((mode&128)&&other&&((rng&7)==0)){
        b=other->p[a];
        if(b==a){b=p[a];if(b==a){*seed=rng;return;}}
    }else if((mode&3)&&(k&3)){
        U *s=st->pt[st->slot];
        int i=2+pick(rng=next(rng),n-4-((mode&3)==2?3:0));
        if((mode&3)!=3){
            int worst=local(ng,s,i,s[i]),oi=i;
            for(int j=0;j<3;j++){
                int ix=(mode&3)==2?oi+j+1:2+pick(rng=next(rng),n-4);
                int u=local(ng,s,ix,s[ix]);if(u<worst){worst=u;i=ix;}
            }
        }
        int v=pick(rng=next(rng),26),best=local(ng,s,i,v);
        for(int j=0;j<3;j++){
            int y=pick(rng=next(rng),26),f=local(ng,s,i,y);
            if(f>best){best=f;v=y;}
        }
        if(rng&4){a=p[s[i]];b=v;}else{a=ct[i];b=r[26*i+p[v]];}
        if(a==b){b=pick(rng=next(rng),25);b+=b>=a;}
    }
    int x=p[a],y=p[b];*seed=rng=next(rng);
    if(fix>=0&&(a==fix||b==fix||x==fix||y==fix))return;
    int joined=x==b,both=x!=a&&y!=b&&!joined;
    int reconnect=both&&(rng&1);
    int np=st->pairs+1-(x!=a)-(y!=b)+reconnect;
    if(np>10)return;
    p[x]=reconnect?y:x;p[y]=reconnect?x:y;
    p[a]=joined?a:b;p[b]=joined?b:a;
    int sc=total(ct,r,p,n,ng,st->pt[st->slot^1]);
    float u=(rng>>8)*(1.0f/16777216.0f);
    if(sc>=st->score||u<expf((sc-st->score)/fmaxf(.03f,heat))){
        st->score=sc;st->pairs=np;st->slot^=1;
    }else{p[a]=x;p[x]=a;p[b]=y;p[y]=b;}
}
__declspec(dllexport) void replica(const U *ct,const U *r,int n,const U *ng,
  int it,int reps,float temp,float end,W seed,int mode,I *scs,U *out){
    /* low bits 1..3 select proposal, bit 2 exchange, 3 staggered,
       4 slow quench, 5 E-lock, 6 CT-lock, 7 parent lead, 8 frequent,
       9,10 length selection, 11 selection, 12 start lock only. */
    int batch=(mode&32||mode&64)?26:(mode&1024)?32:(mode&512)?8:16;
    if(reps%batch||n>255)return;
    int count[26]={0},common=0;
    for(int i=0;i<n;i++)if(++count[ct[i]]>count[common])common=ct[i];
    int lock=(mode&32)?4:(mode&64)?common:-1;
    int step=(mode&256)?12:48;
    for(int round=0;round<reps;round+=batch){
        State state[32]; State *lane[32]; W rng[32];float level[32],heat[32];
        W mix=0xfa5c946d^(seed+round);
        for(int j=0;j<batch;j++){
            State *s=lane[j]=&state[j];s->slot=s->pairs=0;
            for(int i=0;i<26;i++)s->p[i]=i;
            if(lock>=0){s->p[lock]=j;s->p[j]=lock;s->pairs=j!=lock;}
            s->score=total(ct,r,s->p,n,ng,s->pt[0]);
            W g=seed+0xd1b54a35u*(round+j);
            g=(g^(g>>16))*0x7FEB352Du;g=(g^(g>>15))*0x846CA68Bu;g^=g>>16;
            rng[j]=g?g:1;
            float frac=(float)j/(batch-1);
            level[j]=temp*((mode&4||mode&8)?(.40f+.75f*frac):1.f);
        }
        for(int from=0,phase=0;from<it;from+=step,phase++){
            int through=(it-from<step)?it:from+step;
            float frac=(float)from/it;
            float cooling=(mode&16)?fminf(1.f,(1.f-frac)*3.5f):(1.f-frac);
            for(int j=0;j<batch;j++){
                heat[j]=end+(level[j]-end)*cooling;
                const State *other=0;
                if(mode&128)other=lane[pick(mix=next(mix),batch)];
                for(int k=from;k<through;k++){
                    int fix=((mode&4096)&&k>it/2)?-1:lock;
                    update(lane[j],rng+j,heat[j],ct,r,n,ng,mode,fix,k,it,other);
                }
            }
            if((mode&4)&&through<it){
                for(int j=phase&1;j+1<batch;j+=2){
                    State *a=lane[j],*b=lane[j+1];
                    float ratio=(b->score-a->score)*(1.f/heat[j]-1.f/heat[j+1]);
                    float u=((mix=next(mix))>>8)*(1.f/16777216.f);
                    if(ratio>=0||u<expf(ratio)){lane[j]=b;lane[j+1]=a;}
                }
            }
            if((mode&2048)&&(phase%8==7)&&frac<.78f&&frac>.16f){
                for(int j=0;j<batch/4;j++){
                    int lo=0,hi=0;
                    for(int h=1;h<batch;h++){
                        if(lane[h]->score<lane[lo]->score)lo=h;
                        if(lane[h]->score>lane[hi]->score)hi=h;
                    }
                    if(lo!=hi)*lane[lo]=*lane[hi];
                }
            }
        }
        for(int j=0;j<batch;j++){
            State *s=lane[j];scs[round+j]=s->score;
            memcpy(out+26*(round+j),s->p,26);
        }
    }
}
