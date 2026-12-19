/* Find long, approximate local matches to the field lexicon and
 * historical telegraph samples. Each proposed ungapped alignment must
 * have a seed of four consecutive matching observed letters. Score in
 * both directions, through noise and explicitly unknown slots. A second
 * pass rewards adjacent repeated names without requiring an exact seed. */
#include <stdint.h>
#include <string.h>
typedef uint8_t U;typedef int32_t I;
#define API __declspec(dllexport)
#define N 258
typedef struct { I line,off,len; } Location;
static inline int min(int a,int b){return a<b?a:b;}
static inline int weight(const U *w,U x,U y){
    return x==26?-3:(x==y?w[x]:-32);
}
API void findtext(int size,int n,const U *obs,const int *lookup,const Location *pairs,
 const U *text,const I *base,const U *gain,I *out){
    for(int h=0;h<size;h++,obs+=n,out+=12){
        int dp[N]={0},win=0,wl=-1,wi=0,wj=0,wz=0,maxw=0;
        int use[N]={0};
        for(int i=0,ix=0,valid=0;i<n;i++){
            if(obs[i]==26){valid=0;ix=0;continue;}
            ix=(ix%17576)*26+obs[i];if(++valid<4)continue;
            int start=i-3,final=lookup[ix+1];
            if(lookup[ix]==final)continue;
            for(int v=lookup[ix];v<final;v++){
                int id=pairs[v].line,offset=pairs[v].off,len=pairs[v].len;
                const U *seq=text+base[id];
                // This visit considers all local spans around the seed.
                int floor=start-min(offset,start),ceil=i+1+min(len-offset-4,n-i-1);
                int begin=start,end=i+1,high=0,s=0;
                for(int j=start-1;j>=floor;j--){
                    s+=weight(gain,obs[j],seq[j-start+offset]);
                    if(s>high){high=s;begin=j;}
                    if(s<high-65)break;
                }
                const int prefix=high+gain[obs[i-3]]+gain[obs[i-2]]+gain[obs[i-1]]+gain[obs[i]];
                s=0;high=0;
                for(int j=i+1;j<ceil;j++){
                    s+=weight(gain,obs[j],seq[j-start+offset]);
                    if(s>high){high=s;end=j+1;}
                    if(s<high-65)break;
                }
                int value=prefix+high;
                int span=end-begin,aligned=begin-start+offset;
                // Bonus for a full unit, and for a match at the start.
                if(span==len)value+=13;
                if(begin==0&&aligned==0)value+=7;
                if(value>win){win=value;wl=id;wi=aligned;wj=begin;wz=span;}
                if(span==len&&value>maxw)maxw=value;
                // Keep the best ending location for each start. Where
                // values tie, favor the more compact span.
                if(value>use[begin]>>9)use[begin]=(value<<9)|end;
            }
        }
        for(int i=0;i<n;i++){
            if(dp[i]>dp[i+1])dp[i+1]=dp[i];
            int x=(use[i]>>9)-107,j=use[i]&511;
            if(x>0&&dp[i]+x>dp[j])dp[j]=dp[i]+x;
        }
        // The common military spelling XplacenameXplacenameX. Include
        // forms with either/both X's missing; discourage periodic filler.
        int best=0,where=0,which=0,matches=0,unique=0;
        for(int gap=5;gap<=18;gap++){
            for(int i=0;i+2*gap<=n+1;i++){
                int d=0,x=0,c=0;uint32_t used=0;
                for(int j=0;j<gap-1;j++){
                    int a=obs[i+j],b=obs[i+j+gap];
                    if(a==26||b==26)d-=2;
                    else if(a==b){
                        c++;d+=gain[a];used|=1u<<a;
                    }else d-=20;
                }
                int u=__builtin_popcount(used);
                if(c<3)continue;
                if(i>0&&obs[i-1]==23)x++;
                if(obs[i+gap-1]==23)x++;
                if(i+2*gap<=n&&obs[i+2*gap-1]==23)x++;
                d+=18*x-11*(c-u);
                if(d>best){best=d;where=i;which=gap;matches=c;unique=u;}
            }
        }
        out[0]=win;out[1]=wl;out[2]=wi;out[3]=wj;out[4]=wz;out[5]=maxw;out[6]=dp[n];
        out[7]=best;out[8]=where;out[9]=which;out[10]=matches;out[11]=unique;
    }
}
