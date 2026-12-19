/* Small Enigma-I crib search, x86 AVX2. An edge a-b at character i
 * enforces P(b)=R_i(P(a)); P is a reciprocal board with ten leads.
 * A shortest closed walk is screened for fixed points in 26 lanes.
 * The scalar DFS also propagates every implied reciprocal assignment.
 * All undecided letters are 255 in the returned PARTIAL boards. */
#include <stdint.h>
#include <string.h>
#include <immintrin.h>
#include <limits.h>
typedef uint8_t U;
typedef int32_t I;
typedef uint32_t W;
#define API __declspec(dllexport)
#define M 256
typedef struct { I id; U p[26]; U unclaimed,count; } Hit;
typedef struct {
    const U *r[M];
#ifdef TWINS
    const U *second[M];
#endif
    I deg[26],ne;
    U other[26][M],pos[26][M],order[26];
    int n,root,looplen;
    U loop[M];
    int size,vertex[26],arc[26],parent[26];
    U p[26], stack[26]; int k, pairs;
    Hit *hits;
    I cap,nhit,id;
} State;
static inline int assign(State *s,int a,int b) {
    if (s->p[a]!=255) return s->p[a]==b;
    if (s->p[b]!=255 || (a!=b && s->pairs==10)) return 0;
    s->p[a]=b; s->stack[s->k++]=a;
    if (a!=b){s->p[b]=a;s->stack[s->k++]=b;s->pairs++;}
    return 1;
}
static inline int propagate(State *s,int i){
    for(;i<s->k;i++){
        int a=s->stack[i], v=s->p[a];
        for(int j=0;j<s->deg[a];j++){
            int b=s->other[a][j];
            int idx=s->pos[a][j];
            const U *row=s->r[idx];
            int u=row[v];
#ifdef TWINS
            if(s->second[idx])u=s->second[idx][u];
#endif
            if(!assign(s,b,u))return 0;
        }
    }
    return 1;
}
static void extend(State *s,int depth){
    while(depth<s->ne && s->p[s->order[depth]]<26)depth++;
    int k0=s->k, p0=s->pairs;
    if(k0-2*p0>6)return;
    if(depth==s->ne){
        if (s->nhit<s->cap) {
            Hit *h=s->hits+(s->nhit++);
            h->id=s->id;memcpy(h->p,s->p,26);h->count=s->pairs;h->unclaimed=26-s->k;
        } else s->nhit=s->cap+1;
        return;
    }
    int a=s->order[depth];
    for(int b=0;b<26;b++){
        if(s->p[b]!=255)continue;
        if(assign(s,a,b) && propagate(s,k0))extend(s,depth+1);
        while(s->k>k0)s->p[s->stack[--s->k]]=255;
        s->pairs=p0;
        if(p0==10 && b>=a)break;
    }
}
static inline __m256i shuffle26(const U *r,__m256i v){
    __m256i a=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)r));
    __m256i b=_mm256_broadcastsi128_si256(_mm_loadu_si128((const __m128i*)(r+16)));
    __m256i m=_mm256_cmpgt_epi8(v,_mm256_set1_epi8(15));
    return _mm256_blendv_epi8(_mm256_shuffle_epi8(a,v),_mm256_shuffle_epi8(b,v),m);
}
static inline __m256i followarc(const State *s,int idx,__m256i v){
    v=shuffle26(s->r[idx],v);
#ifdef TWINS
    if(s->second[idx])v=shuffle26(s->second[idx],v);
#endif
    return v;
}
/* With an acyclic menu, few of the 26 possible images of a high
 * degree vertex extend across the tree. Evaluate every root image in
 * parallel. For each pair a,b already visited, there are two necessary
 * constraints: P(a) != P(b) and (P(a) == b) iff (P(b) == a).
 * Keep scalar propagation for all surviving candidates. */
#ifndef LEGACY
static void largest_tree(State *s){
    int n=0;W seen=0;
    for(int i=0;i<s->ne;i++){
        int root=s->order[i];
        if(seen>>root&1)continue;
        int q[26],p[26]={0},e[26]={0}; q[0]=root;int size=1;seen|=1u<<root;
        for(int k=0;k<size;k++){
            int x=q[k];
            for(int j=0;j<s->deg[x];j++){
                int y=s->other[x][j];
                if((seen>>y)&1)continue;
                seen|=1u<<y;
                p[size]=k;e[size]=s->pos[x][j];q[size++]=y;
            }
        }
        if(size>n){
            n=size;
            for(int j=0;j<n;j++){
                s->vertex[j]=q[j];s->arc[j]=e[j];s->parent[j]=p[j];
            }
        }
    }
    for(int i=0;i<s->ne;i++)if(s->order[i]==s->vertex[0]){
        s->order[i]=s->root;break;
    }
    s->root=s->order[0]=s->vertex[0];s->size=n<12?n:12;
}
static inline W possible_tree(const State *s){
    __m256i v[12],c[12];
    v[0]=_mm256_setr_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31);
    c[0]=_mm256_set1_epi8((char)s->vertex[0]);
    __m256i bad=_mm256_setzero_si256();
    W survivors=0x3ffffff;
    for(int j=1;j<s->size;j++){
        __m256i val=followarc(s,s->arc[j],v[s->parent[j]]);
        __m256i y=_mm256_set1_epi8((char)s->vertex[j]);
        v[j]=val;c[j]=y;
        #pragma clang loop unroll_count(2)
        for(int i=0;i<j;i++){
            __m256i eq=_mm256_cmpeq_epi8(v[i],val);
            __m256i clash=_mm256_xor_si256(_mm256_cmpeq_epi8(v[i],y),_mm256_cmpeq_epi8(val,c[i]));
            bad=_mm256_or_si256(bad,_mm256_or_si256(eq,clash));
        }
        survivors=~(W)_mm256_movemask_epi8(bad)&0x3ffffff;
        if(!survivors)break;
    }
    return survivors;
}
#endif
static inline W candidates(const State *s){
#ifdef LEGACY
    if (!s->looplen)return 0x3ffffffu;
#else
    if (!s->looplen)return possible_tree(s);
#endif
    const __m256i ident=_mm256_setr_epi8(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26,27,28,29,30,31);
    __m256i vals=_mm256_loadu_si256((const __m256i*)s->r[s->loop[0]]);
#ifdef TWINS
    if(s->second[s->loop[0]])vals=shuffle26(s->second[s->loop[0]],vals);
#endif
    for(int k=1;k<s->looplen;++k)vals=followarc(s,s->loop[k],vals);
    return (W)_mm256_movemask_epi8(_mm256_cmpeq_epi8(vals,ident))&0x3ffffffu;
}
// Three rows per edge in ed: plain, cipher, zero-based absolute position.
// scr is [676][52][32] with duplicated right-core rows for wraparound.
API int findmenus(const U *scr,const U *steps,int n,int lo,int hi,
    const U *ed,int edges,const U *ord,int ne,const U *loop,int len,
    Hit *hits,int cap){
    State s;
    memset(&s,0,sizeof(s));
    memset(s.p,255,26);s.n=n;s.hits=hits;s.cap=cap;s.ne=ne;
#ifdef TWINS
    // Each observation is (a,b,x,y). For fixed plaintext y=255.
    // For equal plaintext at x and y use R_y R_x and its reverse.
    // Identical ciphertext at two locations is a valid length-1 cycle.
    if(edges>127)return cap+1;
#endif
    for(int i=0;i<edges;i++){
#ifdef TWINS
        int a=ed[4*i],b=ed[4*i+1];
        if(a==b&&ed[4*i+3]==255)return 0;
        s.other[a][s.deg[a]]=b;s.pos[a][s.deg[a]++]=2*i;
        s.other[b][s.deg[b]]=a;s.pos[b][s.deg[b]++]=2*i+1;
#else
        int a=ed[3*i],b=ed[3*i+1];
        if(a==b)return 0;
        s.other[a][s.deg[a]]=b; s.pos[a][s.deg[a]++]=i;
        s.other[b][s.deg[b]]=a; s.pos[b][s.deg[b]++]=i;
#endif
    }
    memcpy(s.order,ord,ne);s.root=ord[0];
    s.looplen=len;memcpy(s.loop,loop,len);
#ifndef LEGACY
    if(!len)largest_tree(&s);
#endif
    for(int h=lo;h<hi;h++){
        const U *ds=steps+h*n;
        for(int lm=0;lm<676;lm++){
            int l=lm/26,m=lm%26;
            for(int i=0;i<edges;i++){
#ifdef TWINS
                int pos=ed[4*i+2],d=ds[pos];
                int row=(((l+(d>>4))%26*26+(m+(d&15))%26)*52+(pos+1)%26);
                const U *rx=scr+row*32;
                pos=ed[4*i+3];
                if(pos==255){s.r[2*i]=s.r[2*i+1]=rx;}
                else {
                    d=ds[pos];
                    row=(((l+(d>>4))%26*26+(m+(d&15))%26)*52+(pos+1)%26);
                    s.r[2*i]=s.second[2*i+1]=rx;
                    s.r[2*i+1]=s.second[2*i]=scr+row*32;
                }
#else
                int pos=ed[i*3+2],d=ds[pos];
                int row=(((l+(d>>4))%26*26+(m+(d&15))%26)*52+(pos+1)%26);
                s.r[i]=scr+row*32;
#endif
            }
            for(int r=0;r<26;r++){
                s.id=(h*676+lm)*26+r;
                W mask=candidates(&s);
                while(mask){
                    int b=__builtin_ctz(mask);mask&=mask-1;
                    s.k=s.pairs=0;
                    memset(s.p,255,26);
                    if(assign(&s,s.root,b)&&propagate(&s,0))extend(&s,1);
                    if(s.nhit>cap)return s.nhit;
                }
#ifdef TWINS
                for(int i=0;i<2*edges;i++){
                    s.r[i]+=32;if(s.second[i])s.second[i]+=32;
                }
#else
                for(int i=0;i<edges;i++)s.r[i]+=32;
#endif
            }
        }
    }
    return s.nhit;
}

