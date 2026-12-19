/* Fixed physical setup. Finish a nearly complete 10-lead board, or
 * improve it by interchanging two loose/connected contacts. Test the
 * indicator before scoring, and retain the original path and start.
 * Scores are four-gram objective values, ties are broken deterministically.
 */
#include <stdint.h>
#include <string.h>
typedef uint8_t U;typedef int32_t I;typedef int64_t L;
static inline int mod(int v){return v>=26?v-26:v;}
typedef struct {
    U scr[256*26],head[3*26],p[26],best[26],st[3];
    const U *q,*ct,*enc;int n,score,mode,lo;
    L tried,eligible;
} Context;
static inline void eval(Context *z,int mode){
    const U *p=z->p,*s=z->scr,*q=z->q;
    z->tried++;
    for(int i=0;i<3;i++)if(z->head[26*i+p[z->enc[i]]]!=p[z->st[i]])return;
    z->eligible++;
    int v=0,j=0,a=0,b=0,c=0;
    for(int i=0;i<z->n;i++){
        U x=z->ct[i];if(x==26){j=0;continue;}
        int d=p[s[26*i+p[x]]];
        if(j>=3)v+=q[17576*a+676*b+26*c+d];
        else if(j==2)v+=q[456976+676*b+26*c+d];
        else if(j==1)v+=q[456976+17576+26*c+d];
        a=b;b=c;c=d;j++;
    }
    if(v>z->score){z->score=v;memcpy(z->best,z->p,26);z->mode=mode;}
}
static void complete(Context *z,const U *u,int n,int left,int mode){
    U *p=z->p;
    for(int i=0;i<=n-2*left;i++){
        int a=u[i];if(p[a]!=a)continue;
        for(int j=i+1;j<n;j++){
            int b=u[j];if(p[b]!=b)continue;
            p[a]=b;p[b]=a;
            if(left==1)eval(z,mode);else complete(z,u+i+1,n-i-1,left-1,mode);
            p[a]=a;p[b]=b;
        }
    }
}
static void improve(Context *z){
    U a[13],b[13],u[26],*p=z->p;
    int n=0,k=0;
    for(int j=0;j<26;j++){
        if(p[j]>j){a[k]=j;b[k++]=p[j];}
        if(p[j]==j)u[n++]=j;
    }
    if(k<z->lo||k>10)return;
    if(k<10){complete(z,u,n,10-k,10-k);return;}
    eval(z,0);
    for(int j=0;j<10;j++){
        int x=a[j],y=b[j];
        for(int i=0;i<n;i++){
            int v=u[i];
            p[v]=x;p[x]=v;p[y]=y;eval(z,11);
            p[v]=y;p[y]=v;p[x]=x;eval(z,11);
            p[x]=y;p[y]=x;p[v]=v;
        }
        for(int i=j+1;i<10;i++){
            int v=a[i],w=b[i];
            p[v]=x;p[x]=v;p[w]=y;p[y]=w;eval(z,12);
            p[v]=y;p[y]=v;p[w]=x;p[x]=w;eval(z,12);
            p[x]=y;p[y]=x;p[v]=w;p[w]=v;
        }
        // Remove a pair, insert a disjoint pair of loose contacts.
        p[x]=x;p[y]=y;
        for(int i=0;i<n;i++)for(int h=i+1;h<n;h++){
            int v=u[i],w=u[h];p[v]=w;p[w]=v;eval(z,13);p[v]=v;p[w]=w;
        }
        p[x]=y;p[y]=x;
    }
}
__declspec(dllexport) void repair(int count,int n,const U *scr,const U *sched,const U *ct,const U *h,const U *q,
 const I *ids,const I *rings,const U *starts,const U *boards,int rounds,int lo,
 I *scores,U *out,U *modes,L *metrics){
    Context z;
    if(n>255||lo<7||lo>10||rounds<1)return;
    z.ct=ct;z.enc=h+9;z.q=q;z.n=n;z.lo=lo;
    z.tried=0;z.eligible=0;
    for(int i=0;i<count;i++,boards+=26,out+=26,starts+=3){
        int id=ids[i],r=rings[i],left=id/676%26,mid=id/26%26,right=id%26;
        const U *steps=sched+(id/17576)*n;
        for(int j=0;j<n;j++){
            int val=steps[j];
            right=mod(right+1);
            int row=(mod(left+val/16)*26+mod(mid+val%16))*26+right;
            memcpy(z.scr+j*26,scr+row*26,26);
        }
        for(int j=0;j<3;j++){
            int row=(mod(26+h[3*j]-r/676)*26+mod(26+h[3*j+1]-r/26%26))*26+mod(26+h[3*j+2]-r%26);
            memcpy(z.head+j*26,scr+row*26,26);
        }
        memcpy(z.st,starts,3);memcpy(z.p,boards,26);memcpy(z.best,boards,26);
        z.score=-1;z.mode=255;
        for(int j=0;j<rounds;j++){
            int old=z.score;
            improve(&z);
            if(z.score==old||!memcmp(z.p,z.best,26))break;
            memcpy(z.p,z.best,26);
        }
        scores[i]=z.score;modes[i]=z.mode;memcpy(out,z.best,26);
    }
    metrics[0]=z.tried;metrics[1]=z.eligible;
}
