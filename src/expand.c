#include <stdint.h>
#include <string.h>
typedef unsigned char U;
typedef int32_t I;
typedef struct { I id; U p[26]; U unclaimed,count; } Hit;
typedef struct {U *dest;I *idx; int size,limit,k;U p[26];} Out;
static void more(Out *o,uint32_t pool,int left){
    if(o->size>=o->limit)return;
    if(!left){
        memcpy(o->dest+26*o->size,o->p,26);
        o->idx[o->size++]=o->k;return;
    }
    if(__builtin_popcount(pool)<2*left)return;
    int x=__builtin_ctz(pool);
    pool&=pool-1;
    if(__builtin_popcount(pool)>=2*left)more(o,pool,left);
    for(uint32_t h=pool;h;h&=h-1){
        int y=__builtin_ctz(h);
        o->p[x]=y;o->p[y]=x;
        more(o,pool^(1u<<y),left-1);
        o->p[y]=y;
    }
    o->p[x]=x;
}
__declspec(dllexport) int expand(const Hit *hits,int n,int cap,U *boards,I *idx){
    Out o={.dest=boards,.idx=idx,.size=0,.limit=cap};
    for(int i=0;i<n;i++){
        uint32_t mask=0;
        for(int j=0;j<26;j++){
            if(hits[i].p[j]==255){o.p[j]=j;mask|=1u<<j;}
            else o.p[j]=hits[i].p[j];
        }
        o.k=i;
        more(&o,mask,10-hits[i].count);
        if(o.size>=cap)break;
    }
    return o.size;
}
