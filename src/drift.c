/* Exact placement of two hypothesized missing symbols relative to n
 * observed positions. Both can be before a letter or after the end.
 * One state means a shift has just happened, so the next trigram must
 * also score neutral. Unknown symbols in ct consume positions as usual.
 */
#include <stdint.h>
#include <string.h>
typedef unsigned char U;
typedef int32_t I;
typedef struct {int val,x,y;} State;
static inline State high(State a,State b){return b.val>a.val?b:a;}
static inline I md(I x){return x>=26?x-26:x;}
__declspec(dllexport) void score_drift(int num, const I *ids, const U *pl,
               const U *steps,const U *base,const U *ct,int n,
               const U *ng,int mu,I *out,U *text) {
    for(int k=0;k<num;k++,pl+=26,out+=3,text+=n+2){
        int id=ids[k],h=id/17576,l=(id/676)%26,m=(id/26)%26,r=id%26;
        const U *ds=steps+h*(n+2),*row[258];
        for(int i=0;i<n+2;i++){
            r=md(r+1);int a=md(l+(ds[i]>>4)),b=md(m+(ds[i]&15));
            row[i]=base+((a*26+b)*26+r)*26;
        }
        U vals[3][256];int consecutive=0;
        State p0={0,n,n},p1={0,0,n},p2={0,0,0},g1={0,1,n},g2={0,1,1};
        for(int i=0;i<n;i++){
            int t[3]={0,0,0};consecutive=ct[i]==26?0:consecutive+1;
            for(int j=0;j<=2;j++){
                U *v=vals[j];
                v[i]=ct[i]==26?26:pl[row[i+j][pl[ct[i]]]];
                if(consecutive>=3)t[j]=(int)ng[(v[i-2]*26+v[i-1])*26+v[i]]-mu;
            }
            if(i<2)continue;
            State h1={p0.val,i,n},h2=high((State){p0.val,i,i},high(p1,g1));h2.y=i;
            p0.val+=t[0];p1.val+=t[1];p2.val+=t[2];
            p1=high(p1,g1);p2=high(p2,g2);g1=h1;g2=h2;
        }
        State best=high(p0,high(high(p1,g1),high(p2,g2)));
        out[0]=best.val+(n-2)*mu;out[1]=best.x;out[2]=best.y;
        memset(text,26,n+2);
        for(int i=0;i<n;i++){
            int sh=(i>=best.x)+(i>=best.y);
            text[i+sh]=vals[sh][i];
        }
    }
}
