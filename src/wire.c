/* Test likely transmission errors against the actual scrambler maps.
 * Aligned raw observations are immutable. A candidate dictionary word
 * contributes a likelihood ratio rather than overwriting letters.
 * This module is for the 3-wheel, historical German Dienst Enigma only.
 */
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned char U;
typedef int32_t I;
typedef struct { int start,offset,length,id; float cost; } Loc;
typedef struct {float sum,gain,extra,high,clean;int words,hit,miss,prev,word;} Path;
#define N 258
static inline int md(int a){return a>=26?a-26:a;}
__declspec(dllexport) void wire_score(int count,int n,
 const U *full,const I *index,const U *boards,const U *steps,const U *base,
 const I *lookup,const Loc *rows,const U *vocab,const float *fallback,const float *conditional,
 const float *error,float ok,float bad,float *out,int *links){
 if(n>N-2||n<1)return;
 for(int h=0;h<count;h++,full+=n,boards+=26,out+=10){
    Path state[N]={0};
    for(int i=1;i<=n;i++)state[i].sum=-1e9f;
    int id=index[h],l=id/676%26,m=id/26%26,r=id%26;
    const U *seq=steps+(id/17576)*n;
    const U *maps[N];int obs[N];
    float bg[N],cond[N],maxGain=0;
    bg[0]=cond[0]=0;
    for(int i=0;i<n;i++){
        r=md(r+1);
        int row=(md(l+(seq[i]>>4))*26+md(m+(seq[i]&15)))*26+r;
        maps[i]=base+row*26;
        U c=full[i];
        if(c<26)obs[i]=(boards[maps[i][boards[c]]]*26+c)*676;
        int prev=(i>0&&full[i-1]!=26)?full[i-1]:26;
        int prv=(i>1&&prev!=26)?full[i-2]:26;
        float q=conditional[(prv*27+prev)*27+c];
        cond[i+1]=cond[i]+q;
        bg[i+1]=bg[i]+fallback[c]+q*.26f;
    }
    int code=0,run=0;
    for(int i=0;i<n;i++){
        float common=state[i].sum+bg[i+1]-bg[i];
        if(common>state[i+1].sum){
            Path t=state[i];t.prev=i;t.word=-1;t.sum=common;state[i+1]=t;
        }
        if(full[i]==26){run=code=0;continue;}
        code=(code%676)*26+full[i];run++;
        if(run<2)continue;
        for(int k=2;k<=3&&k<=run;k++){
            int key=(k==2?17576+code%676:code),stop=lookup[key+1];
            for(int j=lookup[key];j<stop;j++){
                const Loc *w=rows+j;
                int a=i-k+1-w->offset,b=a+w->length;
                if(a<0||b>n)continue;
                const U *word=vocab+w->start;
                int lim=(w->length*2+1)/5,hit=0,miss=0,wrong[34];
                for(int q=0;q<w->length;q++){
                    if(full[a+q]==26)continue;
                    if(word[q]==full[a+q])hit++;
                    else{wrong[miss++]=q;if(miss>lim)break;}
                }
                if(miss>lim)continue;
                float u=hit*ok+miss*bad+w->cost;
                float def=bg[b]-bg[a];
                // Upper bound on the log ratio for a wrong choice is log(25).
                if(u+miss*3.219f<=def)continue;
                float extra=0;
                for(int z=0;z<miss;z++){
                    int q=wrong[z],i2=a+q,p=word[q];
                    int cipher=boards[maps[i2][boards[p]]];
                    extra+=error[obs[i2]+cipher*26+p];
                }
                float v=u+extra;
                if(v<=def)continue;
                float gain=v-(cond[b]-cond[a]);
                maxGain=fmaxf(maxGain,gain);
                float score=state[a].sum+v;
                if(score<=state[b].sum)continue;
                Path t=state[a];
                t.sum=score;t.gain+=gain;t.extra+=extra;t.high=fmaxf(t.high,gain);t.clean+=u;
                t.words++;t.hit+=hit;t.miss+=miss;t.prev=a;t.word=w->id;state[b]=t;
            }
        }
    }
    Path t=state[n];
    out[0]=t.sum;out[1]=cond[n];out[2]=t.gain;out[3]=maxGain;out[4]=t.words;
    out[5]=t.hit;out[6]=t.miss;out[7]=bg[n];out[8]=t.extra;out[9]=t.high;
    if(links){
        for(int i=0;i<n;i++)links[i]=-1;
        for(int i=n;i>0;i=state[i].prev)links[state[i].prev]=state[i].word;
        links+=n;
    }
 }
}
