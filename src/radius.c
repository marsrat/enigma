/* Enumerate exactly the ten-lead boards retaining at least 10-r of
   the seed's pairs. Every board omitted on purpose leaves more than
   r new leads to be chosen. Each permitted board has one unique set
   of removed seed pairs. Check the header before processing the body.
   Keep three small heaps for context-free, mixed and crib scores. */
#include <stdint.h>
#include <string.h>
typedef int32_t I;
typedef int64_t L;
typedef uint8_t U;
typedef uint32_t W;
typedef struct {I score; U p[26]; U matches,newpairs;} Rec;
typedef struct {
  U p[26],src[26],a[13],b[13];int pairs,n,depth,cap;
  const U *head,*target,*enc,*rot,*ct,*q,*term;
  Rec *out;int used[3];L *stat;
} Job;
static inline void record(Job *s,int cat,int v,int matches){
    Rec *heap=s->out+cat*s->cap;int n=s->used[cat];
    if(n==s->cap&&v<=heap[0].score)return;
    int j;
    if(n<s->cap){
        j=n;s->used[cat]=n+1;
        while(j&&heap[(j-1)/2].score>v){heap[j]=heap[(j-1)/2];j=(j-1)/2;}
    }else{
        j=0;
        for(;;){
            int h=2*j+1;if(h>=n)break;
            if(h+1<n&&heap[h+1].score<heap[h].score)h++;
            if(heap[h].score>=v)break;
            heap[j]=heap[h];j=h;
        }
    }
    heap[j].score=v;heap[j].matches=matches;heap[j].newpairs=s->depth;
    memcpy(heap[j].p,s->p,26);
}
static inline void evaluate(Job *s){
    const U *p=s->p,*q=s->q;
    s->stat[2*s->depth]++;
    for(int j=0;j<3;j++){
        if(p[s->target[j]]!=s->head[26*j+p[s->enc[j]]])return;
    }
    s->stat[2*s->depth+1]++;
    int a=0,b=0,c=0,v=0,k=0,f=0;
    for(int i=0;i<s->n;i++){
        int x=s->ct[i];if(x==26){k=0;continue;}
        int y=p[s->rot[26*i+p[x]]];
        f+=y==s->term[i];
        if(k>=3)v+=q[17576*a+676*b+26*c+y];
        else if(k==2)v+=q[456976+676*b+26*c+y];
        else if(k==1)v+=q[456976+17576+26*c+y];
        a=b;b=c;c=y;k++;
    }
    record(s,0,v,f);record(s,1,v+44*f,f);record(s,2,v+100000*f,f);
}
static void place(Job *s,W mask,int left){
    if(left==0){evaluate(s);return;}
    if(__builtin_popcount(mask)<2*left)return;
    int a=__builtin_ctz(mask);mask&=mask-1;
    if(__builtin_popcount(mask)>=2*left)place(s,mask,left);
    for(W r=mask;r;r&=r-1){
        int b=__builtin_ctz(r);
        if(s->src[a]==b)continue; /* old pair must be retained or absent */
        s->p[a]=b;s->p[b]=a;
        place(s,mask^(1u<<b),left-1);
        s->p[a]=a;s->p[b]=b;
    }
}
__declspec(dllexport) int radius(int n,int depth,int cap,const U *p,const U *head,
 const U *target,const U *enc,const U *rot,const U *ct,const U *q,const U *term,
 Rec *out,L *stat,I *used){
    if(n<=0||n>255||depth<0||depth>5||cap<1||sizeof(Rec)!=32)return 1;
    Job j={.n=n,.cap=cap,.out=out,.stat=stat,.head=head,.target=target,.enc=enc,.rot=rot,.ct=ct,.q=q,.term=term};
    memcpy(j.src,p,26);
    W free=0;
    for(int i=0;i<26;i++){
        if(p[i]>=26||p[p[i]]!=i)return 2;
        if(p[i]>i){j.a[j.pairs]=i;j.b[j.pairs++]=p[i];}
        if(p[i]==i)free|=1u<<i;
    }
    if(j.pairs>10||j.pairs+depth<10)return 3;
    for(W rem=0;rem<(1u<<j.pairs);rem++){
        j.depth=10-j.pairs+__builtin_popcount(rem);if(j.depth>depth)continue;
        memcpy(j.p,p,26);W pool=free;
        for(W r=rem;r;r&=r-1){
            int k=__builtin_ctz(r);U a=j.a[k],b=j.b[k];
            j.p[a]=a;j.p[b]=b;pool|=(1u<<a)|(1u<<b);
        }
        place(&j,pool,j.depth);
    }
    memcpy(used,j.used,3*sizeof(I));return 0;
}

