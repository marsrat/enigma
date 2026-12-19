/* Fast review for reduced rotor coordinates. The indicator constraint
 * recovers the actual windows and rings, independently of the text score. */
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef unsigned char U;
typedef int32_t I;
#define API __declspec(dllexport)
static inline I md(I x){return x>=26?x-26:x;}
static inline I sub(I x,I y){return md(26+x-y);}
// spec[hw,0] points at first 4-byte (absolute m,r,absorbed l,m) record.
API void indicators(int count, const int *ids, const U *pl, const I *spec,
            const U *members,const U *base,const U *inds,const U *lazy,I *results) {
    for(int k=0;k<count;k++,pl+=26,results+=4) {
        int id=ids[k], ix=id/17576, l=id/676%26,m=id/26%26,r=id%26;
        int hits=0,best=-1,bwin=-1,bring=-1;
        int v0=pl[inds[9]],v1=pl[inds[10]],v2=pl[inds[11]];
        for(int i=spec[ix];i<spec[ix+1];i++){
            const U *h=members+4*i;
            int wm=h[0],wr=h[1],rm=md(sub(wm,m)+h[3]),rr=sub(wr,r);
            if(wr==inds[11]||wm==inds[10])continue;
            int z0=(sub(inds[1],rm)*26+sub(inds[2],rr))*26+v0;
            int z1=(sub(inds[4],rm)*26+sub(inds[5],rr))*26+v1;
            int z2=(sub(inds[7],rm)*26+sub(inds[8],rr))*26+v2;
            int want1=pl[wm],want2=pl[wr];
            for(int l2=0;l2<26;l2++){
                if(base[l2*17576+z2]!=want2)continue;
                int rl=sub(inds[6],l2);
                if(base[sub(inds[3],rl)*17576+z1]!=want1)continue;
                int wl=md(sub(l,h[2])+rl);
                if(base[sub(inds[0],rl)*17576+z0]!=pl[wl])continue;
                hits++;int win=(wl*26+wm)*26+wr;
                if(lazy[win]>best){best=lazy[win];bwin=win;bring=(rl*26+rm)*26+rr;}
            }
        }
        results[0]=hits;results[1]=best;results[2]=bwin;results[3]=bring;
    }
}
API void dec(int count, const int *ids, const U *pl, const U *steps,
             const U *base,const U *ct,int n,U *out){
    for(int k=0;k<count;k++,pl+=26,out+=n){
        int id=ids[k],h=id/17576,l=id/676%26,m=id/26%26,r=id%26;
        const U *sta=steps+h*n;
        for(int i=0;i<n;i++){
            r=md(r+1);
            if(ct[i]==26){out[i]=26; continue;}
            int row=(md(l+(sta[i]>>4))*26+md(m+(sta[i]&15)))*26+r;
            out[i]=pl[base[row*26+pl[ct[i]]]];
        }
    }
}
// Language features independent from the search's military trigram score.
// A Viterbi pass allows unmatched characters. A second pass rewards a
// repeated place name or signature even if a few Morse errors break it up.
API void rankp(int count,int n,const U *pts,const I *trie,const float *quad,float *res){
    for(int k=0;k<count;k++,pts+=n,res+=5){
        float dp[260]={0},lm=0,mx=0;
        int longest=0;
        for(int i=0;i<n;i++){
            int z=0;
            if(i>=3 && pts[i]<26 && pts[i-1]<26 && pts[i-2]<26 && pts[i-3]<26)
                lm+=quad[((pts[i-3]*26+pts[i-2])*26+pts[i-1])*26+pts[i]];
            if(dp[i+1]<dp[i])dp[i+1]=dp[i];
            for(int j=i;j<n && pts[j]<26;j++){
                z=trie[z*27+pts[j]];
                if(!z)break;
                int score=trie[z*27+26];
                if(score<=0)continue;
                if(dp[j+1]<dp[i]+score)dp[j+1]=dp[i]+score;
                if(mx<score)mx=score;
                if(longest<j-i+1)longest=j-i+1;
            }
        }
        float best=0;
        for(int gap=4;gap<=17 && gap*2<=n+1;gap++){
            int val=0,run=0;
            for(int i=gap;i<n;i++){
                int same=pts[i]==pts[i-gap]&&pts[i]!=26;
                val+=same?4:-6;
                if(val<0)val=0;
                if(val>run)run=val;
            }
            if(run>best)best=(float)run;
        }
        res[0]=dp[n]/100;res[1]=mx/100;res[2]=longest;res[3]=lm;res[4]=best;
    }
}

