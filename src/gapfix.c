/* Four-gram optimization after the two-extra-gaps search.
 * Board generation and physical header check follow physical.c.
 * Both gaps can occur at either end, including coincident insertions.
 * The score at a break is neutral for all four-grams crossing it. */
#include <stdint.h>
#include <string.h>
typedef uint8_t U;typedef int32_t I;typedef int64_t L;
static inline int mod(int v){return v>=26?v-26:v;}
typedef struct {
    U scr[256*26],head[3*26],p[26],best[26],st[3];
    const U *q,*ct,*enc;int n,score,mode,lo;
    L tried,eligible;
} Context;
static inline int more(int a,int b){return a>b?a:b;}
#define MU 105
/* z(k) best prefix score with zero insertions, b(k) with one.
 * Keep the two preceding states.  Mature states a1,a2 have at
 * least three subsequent letters after the last insertion. */
static inline int align4(const Context *z,const U *p,I *out,U *text){
    int n=z->n-2;
    const U *s=z->scr,*q=z->q;
    int z0=0,z1=0,z2=0,b0=0,b1=0,b2=0,a1=0,a2=0;
    int bx0=0,bx1=0,bx2=0,x1=0,x2=0,y2=0;
    int a[3]={0},b[3]={0},c[3]={0},run=0;
    for(int i=0;i<n;i++){
        int val[3]={0,0,0};
        int h=z->ct[i];
        if(h!=26){
            h=p[h];run++;
            for(int j=0;j<3;j++){
                int d=p[s[26*(i+j)+h]];
                if(run>=4)val[j]=q[17576*a[j]+676*b[j]+26*c[j]+d]-MU;
                a[j]=b[j];b[j]=c[j];c[j]=d;
            }
        }else run=0;
        if(i<3)continue;
        if(out){
            if(a2+val[2]<b2){x2=bx2;y2=i-2;}
            if(a1+val[1]<z2)x1=i-2;
        }
        a2=more(a2+val[2],b2);a1=more(a1+val[1],z2);
        z2=z1;z1=z0;z0+=val[0];
        b2=b1;b1=b0;b0=more(more(z0,z1),more(z2,a1));
        if(out){bx2=bx1;bx1=bx0;bx0=b0==a1?x1:b0==z2?i-1:b0==z1?i:i+1;}
    }
    int high=more(more(a2,b2),more(b1,b0));
    if(out){
        if(high!=a2){
            if(high==b2){x2=bx2;y2=n-2;}
            else if(high==b1){x2=bx1;y2=n-1;}
            else{x2=bx0;y2=n;}
        }
        out[0]=x2;out[1]=y2;
        memset(text,26,n+2);
        for(int k=0;k<n;k++)if(z->ct[k]!=26){
            int i=k+(k>=x2)+(k>=y2);text[i]=p[s[26*i+p[z->ct[k]]]];
        }
    }
    return high+(n-3)*MU;
}
static inline void eval(Context *z,int mode){
    const U *p=z->p;
    z->tried++;
    for(int i=0;i<3;i++)if(z->head[26*i+p[z->enc[i]]]!=p[z->st[i]])return;
    z->eligible++;
    int v=align4(z,p,NULL,NULL);
    if(v>z->score){z->score=v;memcpy(z->best,z->p,26);z->mode=mode;}
}
__declspec(dllexport) int score_one(int n,const U *scr,const U *ct,const U *q,const U *p,I *out,U *text){
    Context z;
    if(n<6||n>255)return -1;
    z.ct=ct;z.n=n;z.q=q;memcpy(z.scr,scr,26*n);
    return align4(&z,p,out,text);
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
 I *scores,U *out,U *modes,L *metrics,I *gaps,U *texts){
    Context z;
    if(n<6||n>255||lo<7||lo>10||rounds<1)return;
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
        if(z.score>=0 && align4(&z,z.best,gaps+2*i,texts+i*n)!=z.score)return;
        scores[i]=z.score;modes[i]=z.mode;memcpy(out,z.best,26);
    }
    metrics[0]=z.tried;metrics[1]=z.eligible;
}
