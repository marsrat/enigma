/* Re-read each and every packed terminal board. Match the longest
   suffix occurring in our historical small-message corpus, then chain
   non-overlapping substrings by dynamic programming. Truncated suffix
   automaton built by passage.py. Ciphertext dashes reset both models. */
#include "compact.c"
typedef int32_t I;
__declspec(dllexport) int passage(int cnt,int reps,int n,const L *data,const I *ids,
        const U *steps,const U *base,const U *ct,const W *link,const int16_t *lm,I *result){
    if(n<4 || n>64 || reps<1 || reps>32) return -1;
    for(int j=0;j<cnt;j++){
        int h=ids[j]/17576,l=ids[j]/676%26,m=ids[j]/26%26,r=ids[j]%26;
        const U *st=steps+h*n,*row[64];
        for(int i=0;i<n;i++){
            r=(r==25)?0:r+1;
            row[i]=base+26*(((l+(st[i]>>4))%26*26+(m+(st[i]&15))%26)*26+r);
        }
        U boards[32*26];
        int ret=unpackall(reps,data,boards);if(ret)return j*reps+ret;
        for(int t=0;t<reps;t++,data++,result+=4){
            const U *p=boards+t*26;
            int dp[65],state=0,latest=0,len=0,q=0,run=0,best=0;dp[0]=0;
            for(int i=0;i<n;i++){
                int sv=dp[i],a=ct[i];
                if(a==26){state=0;latest=len=0;}
                else{
                    int c=p[row[i][p[a]]];
                    W next=link[state*26+c];
                    int hit=next>>24;state=next&0xffffff;
                    if(hit>=5){
                        if(hit>best)best=hit;
                        // A suffix of every matched fragment also occurs.
                        for(int k=5;k<=hit;k++){
                            int v=dp[i+1-k]+4*k-14;
                            if(v>sv)sv=v;
                        }
                    }
                    run+=hit>=6;
                    if(len>=3)q+=lm[latest*26+c];
                    latest=(latest%676)*26+c;len++;
                }
                dp[i+1]=sv;
            }
            result[0]=best;result[1]=dp[n];result[2]=run;result[3]=q;
        }
    }
    return 0;
}

