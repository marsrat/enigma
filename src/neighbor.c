/* Indicator-constrained local repair of retained boards.
 * For any one order, precompute the set of 26 possible LEFT rings
 * satisfying each of the two rightmost indicator characters, indexed
 * by middle/right rings, pre-steckered input, and pre-steckered target.
 * Their intersection is usually empty. Test the remaining first
 * character directly. Enumerate all aliases; no lucky-start cut here.
 */
#include <stdint.h>
#include <string.h>
#define API __declspec(dllexport)
typedef uint8_t U;typedef int32_t I;typedef uint32_t W;
typedef struct {I parent,ring,start;U p[26],type,pad;} Hit;
static inline int md(int x){return x>=26?x-26:x;}
static inline int sub(int x,int y){return md(26+x-y);}
typedef struct {
    const W *a,*b;const U *c;
    int mid,fast,left,rmr;
} Eq;
typedef struct {
    int e,i,cap,count,x,y,z;
    Eq eq[676];U p[26];
    Hit *out;int64_t tested;
} Search;
API void makemasks(const U *scr,const U *g,W *tab){
    memset(tab,0,sizeof(W)*676*676*2);
    for(int ell=0;ell<26;ell++)for(int mm=0;mm<26;mm++)for(int rr=0;rr<26;rr++){
        for(int j=1;j<=2;j++){
            int row=(sub(g[3*j],ell)*26+sub(g[3*j+1],mm))*26+sub(g[3*j+2],rr);
            W *r=tab+((mm*26+rr)*2+j-1)*676;
            for(int x=0;x<26;x++)r[26*x+scr[26*row+x]]|=1u<<ell;
        }
    }
}
static inline void check(Search *s,int type){
    const U *p=s->p;
    int a=26*p[s->y],b=26*p[s->z],c=p[s->x];
    s->tested++;
    for(int j=0;j<s->e;j++){
        const Eq *q=s->eq+j;
        W mask=q->a[a+p[q->mid]]&q->b[b+p[q->fast]];
        while(mask){
            int rl=__builtin_ctz(mask);mask&=mask-1;
            int wl=md(q->left+rl);
            if(q->c[rl*26+c]!=p[wl])continue;
            if(s->count>=s->cap){s->count=s->cap+1;return;}
            Hit *h=s->out+s->count++;
            h->parent=s->i;h->ring=rl*676+q->rmr;h->start=wl*676+26*q->mid+q->fast;
            memcpy(h->p,p,26);h->type=type;h->pad=0;
        }
    }
}
static void complete(Search *s,const U *un,int n,int left,int type){
    if(!left){check(s,type);return;}
    U *p=s->p;
    for(int i=0;i<=n-2*left;i++){
        int a=un[i];
        if(p[a]!=a)continue;
        for(int j=i+1;j<n;j++){
            int b=un[j];
            if(p[b]!=b)continue;
            p[a]=b;p[b]=a;
            if(left==1)check(s,type);else complete(s,un+i+1,n-i-1,left-1,type);
            p[a]=a;p[b]=b;
        }
    }
}
static void neighbors(Search *s,int low){
    U *p=s->p,un[26],a[13],b[13];int m=0,n=0;
    for(int i=0;i<26;i++){
        if(p[i]==i)un[n++]=i;
        else if(p[i]>i){a[m]=i;b[m]=p[i];m++;}
    }
    if(m<low||m>10)return;
    if(m<10){complete(s,un,n,10-m,10-m);return;}
    check(s,0);
    for(int i=0;i<m;i++){
        int x=a[i],y=b[i];
        for(int j=0;j<n;j++){
            int z=un[j];
            p[x]=z;p[z]=x;p[y]=y;check(s,11);
            p[y]=z;p[z]=y;p[x]=x;check(s,11);
            p[z]=z;
        }
        for(int j=i+1;j<m;j++){
            int u=a[j],v=b[j];
            p[x]=u;p[u]=x;p[y]=v;p[v]=y;check(s,12);
            p[x]=v;p[v]=x;p[y]=u;p[u]=y;check(s,12);
            p[u]=v;p[v]=u;
        }
        p[x]=y;p[y]=x;
    }
}
API int nearby(int count,const I *ids,const U *boards,const I *spec,const U *members,
               const W *tab,const U *first,const U *g,int low,Hit *out,int cap,int64_t *tested){
    Search s;
    s.out=out;s.cap=cap;s.count=0;s.tested=0;s.x=g[9];s.y=g[10];s.z=g[11];
    for(int i=0;i<count;i++){
        int id=ids[i],q=id/17576,l=id/676%26,m=id/26%26,r=id%26;
        s.e=0;s.i=i;memcpy(s.p,boards+i*26,26);
        for(int j=spec[q];j<spec[q+1];j++){
            const U *z=members+4*j;
            if(z[0]==s.y||z[1]==s.z)continue;
            Eq *e=s.eq+s.e++;
            e->mid=z[0];e->fast=z[1];e->left=sub(l,z[2]);
            e->rmr=26*md(sub(e->mid,m)+z[3])+sub(e->fast,r);
            e->a=tab+1352*e->rmr;e->b=e->a+676;e->c=first+676*e->rmr;
        }
        neighbors(&s,low);
        if(s.count>cap)return s.count;
    }
    *tested=s.tested;return s.count;
}
