// Three-wheel service Enigma. REPS independent lanes share a fixed rotor path.
// Compile-time parameters N, NT, REPS, LEN, and an unrolled scoring fragment.
// Every lane evolves a legal involution, including intermediate states with
// fewer than ten leads. The last iterations cool to a greedy local search.
inline uint rnd(uint x) { x ^= x<<13; x ^= x>>17; return x^(x<<5); }
inline int mod26(int x){return x>=26 ? x-26 : x;}
#define P(x) pb[(((x)&(~3))*NT)+((x)&3)]
inline int score(local const uchar *pb, local const uchar *rot, TABLE const uchar *ng){
    int a,b,c,s=0;
    // SCORE
    return s;
}
__attribute__((reqd_work_group_size(NT,1,1)))
kernel void sa(global const uchar *restrict base,global const uchar *restrict paths,
               global const uchar *restrict gng, global uchar *restrict out,
               uint begin, uint seed, int steps, float temp, float endtemp) {
    int lid=get_local_id(0);
    int loc=get_global_id(0)/REPS;
    int id=begin+loc;
    // paths numbered by distinct offsets relative to the pre-press cores
    int hw=id/17576, core=id%17576;
    int l=core/676, m=(core/26)%26, r=core%26;
    local uchar perm[(NT/REPS)*LEN*26];
    local uchar *rot=perm+(lid/REPS)*LEN*26;
    local uchar boards[NT*28];
    local uchar *pb=boards+lid*4;
#if TL
    local uchar ng[18252];
    for(int i=lid;i<4563;i+=NT)((local uint*)ng)[i]=((global const uint*)gng)[i];
#else
    global const uchar *ng=gng;
#endif
    for(int i=lid%REPS;i<LEN*26;i+=REPS) {
        int pos=i/26;
        int d=paths[hw*LEN+pos];
        int row=(mod26(l+(d>>4))*26+mod26(m+(d&15)))*26+mod26(r+((pos+1)%26));
        rot[i]=base[26*row+i%26];
    }
    for(int i=0;i<26;i++)P(i)=i;
    barrier(CLK_LOCAL_MEM_FENCE);
    uint rng=(id*0x9E3779B9u+(lid%REPS)*0xD1B54A35u+seed);
    rng=(rng^(rng>>16))*0x7FEB352Du; rng=(rng^(rng>>15))*0x846CA68Bu; rng^=rng>>16;
    rng=rng?rng:1;
    int pairs=0;
    int cur=score(pb,rot,ng);
    float dT=(endtemp-temp)/steps;
    for(int k=0;k<steps;k++,temp+=dT) {
        rng=rnd(rng);
        int a=((rng&65535)*26)>>16, b=((rng>>16)*25)>>16;
        b+=b>=a;
        int x=P(a), y=P(b);
        rng=rnd(rng);
        int joined=(x==b);
        int both=(x!=a && y!=b && !joined);
        int reconnect=(both && (rng&1));
        int np=pairs+1-(x!=a)-(y!=b)+reconnect;
        // joined => -1. Two unmatched => +1. Two leads may become one or two.
        P(x)=reconnect?y:x;
        P(y)=reconnect?x:y;
        P(a)=joined?a:b;
        P(b)=joined?b:a;
        int sc=score(pb,rot,ng);
        float u=(rng>>8)*(1.0f/16777216.0f);
        int accept=(np<=10) && (sc>=cur || u<native_exp((sc-cur)/fmax(0.03f,temp)));
        if(accept){cur=sc;pairs=np;}
        else{P(a)=x;P(x)=a;P(b)=y;P(y)=b;}
    }
    // Retain the best restart for each rotor path.
    local int final[NT];
    final[lid]=cur;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lid%REPS==0){
        int top=lid;
        for(int i=lid+1;i<lid+REPS;++i)if(final[i]>final[top])top=i;
        out+=32*loc;
        *((global int*)out)=final[top];
        pb=boards+top*4;
        for(int i=0;i<26;++i)out[i+4]=P(i);
    }
}
