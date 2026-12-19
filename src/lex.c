/* An approximate Viterbi tokenization for noisy Army traffic.
 * All scores are in log units relative to an independent uniform source.
 * Index by every exact triple (or exact double for two-letter tokens).
 * The fallback is a discounted unknown-letter channel.
 * Missing slots consume a keypress but give no emission evidence.
 */
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef unsigned char U;
typedef int32_t I;
typedef struct { int start,offset,length,id; float cost; } Loc;
typedef struct {float best,lexg,maxg,prev;int nwords,used,diff,word;} Stat;
#define N 258
__declspec(dllexport) void tokenize(int size,int n,const U *full,const int *lookup,
 const Loc *rows,const U *vocab,const float *fallback,const float *conditional,
 float ok,float bad,float *out,int *links){
    if(n>N-2||n<1)return;
    for(int example=0;example<size;example++,full+=n,out+=8){
        Stat dp[N]={0};
        for(int i=1;i<=n;i++)dp[i].best=-1e9f;
        float bg[N],norm[N],mx=0;
        bg[0]=norm[0]=0;
        for(int i=0;i<n;i++){
            U c=full[i];int bm=(i>0&&full[i-1]!=26)?full[i-1]:26;
            int am=(i>1&&bm!=26)?full[i-2]:26;
            float base=conditional[(am*27+bm)*27+c];
            norm[i+1]=norm[i]+base;
            bg[i+1]=bg[i]+fallback[c]+base*.26f;
        }
        int ix=0,run=0;
        for(int i=0;i<n;i++){
            Stat t=dp[i];
            float v=t.best+bg[i+1]-bg[i];
            if(v>dp[i+1].best){
                t.best=v;t.word=-1;t.prev=i;dp[i+1]=t;
            }
            if(full[i]==26){run=ix=0;continue;}
            ix=ix%676*26+full[i];run++;
            if(run<2)continue;
            for(int k=2;k<=3&&k<=run;k++){
                int key=k==2?17576+(ix%676):ix;
                int stop=lookup[key+1];
                for(int j=lookup[key];j<stop;j++){
                    const Loc *e=rows+j;int a=i-k+1-e->offset;
                    if(a<0||a+e->length>n)continue;
                    int b=a+e->length,miss=0,good=0;
                    const U *p=vocab+e->start;
                    // A token with too many errors cannot beat fallback.
                    // The generous ratio is an empirical speed cut, not a proof.
                    int lim=(e->length*2+1)/5;
                    for(int q=0;q<e->length;q++){
                        if(full[a+q]==26)continue;
                        if(full[a+q]==p[q])good++;
                        else if(++miss>lim)break;
                    }
                    if(miss>lim)continue;
                    float val=good*ok+miss*bad+e->cost;
                    float gain=val-(bg[b]-bg[a]);
                    if(gain<=0)continue;
                    float adv=val-(norm[b]-norm[a]);
                    if(adv>mx)mx=adv;
                    float candidate=dp[a].best+val;
                    if(candidate<=dp[b].best)continue;
                    Stat u=dp[a];
                    u.best=candidate;u.lexg+=adv;u.maxg=fmaxf(u.maxg,adv);
                    u.prev=a;u.nwords++;u.used+=good;u.diff+=miss;u.word=e->id;
                    dp[b]=u;
                }
            }
        }
        Stat t=dp[n];
        out[0]=t.best;out[1]=norm[n];out[2]=t.lexg;out[3]=mx;
        out[4]=t.nwords;out[5]=t.used;out[6]=t.diff;out[7]=bg[n];
        if(links){
            for(int i=0;i<n;i++)links[i]=-1;
            for(int i=n;i>0;i=(int)dp[i].prev)links[(int)dp[i].prev]=dp[i].word;
            links+=n;
        }
    }
}
