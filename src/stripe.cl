// A cohort of 26 trials shares all middle/slow-wheel paths of one
// right-notch tour. Each lane has a different first right turnover.
// Store exactly the wiring rows that occur, packed in time-major order.
inline uint rnd(uint x) { x ^= x<<13; x ^= x>>17; return x^(x<<5); }
inline int md(int x){return x>=26?x-26:x;}
#define P(x) pb[(((x)&(~3))*NT)+((x)&3)]
inline int score(local const uchar *pb, local const uchar *rot, TABLE const uchar *ng, int phase){
    int a,b,c,s=0;
    // SCORE
    return s;
}
__attribute__((reqd_work_group_size(NT,1,1)))
kernel void stripe(global const uchar *restrict base,global const uint *restrict rows,
               global const uchar *restrict gng, global uchar *restrict out,
               uint begin, uint seed, int steps, float temp, float endtemp) {
    int lid=get_local_id(0);
    int bucket=lid/(32*REPS);
    int loc=get_group_id(0)*NC+bucket;
    int core=begin+loc;
    int l=core/676, m=(core/26)%26, r=core%26;
    int phase=lid%32;
    local uchar perm[NC*NROWS*26];
    local uchar *rot=perm+bucket*NROWS*26;
    local uchar boards[NT*28];
    local uchar *pb=boards+lid*4;
#if TL
    local uchar ng[18252];
    for(int i=lid;i<4563;i+=NT)((local uint*)ng)[i]=((global const uint*)gng)[i];
#else
    global const uchar *ng=gng;
#endif
    int lb=lid%(32*REPS);
    for(int i=lb;i<NROWS*26;i+=32*REPS) {
        int d=rows[i/26];
        int row=(md(l+(d>>16))*26+md(m+((d>>8)&255)))*26+md(r+(d&255));
        rot[i]=base[26*row+i%26];
    }
    for(int i=0;i<26;i++)P(i)=i;
    barrier(CLK_LOCAL_MEM_FENCE);
    int ph=min(25,phase);
    uint rng=(core*0x9E3779B9u+lb*0xD1B54A35u+seed);
    rng=(rng^(rng>>16))*0x7FEB352Du; rng=(rng^(rng>>15))*0x846CA68Bu; rng^=rng>>16;
    rng=rng?rng:1;
    int pairs=0;
    int cur=score(pb,rot,ng,ph);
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
        P(x)=reconnect?y:x;
        P(y)=reconnect?x:y;
        P(a)=joined?a:b;
        P(b)=joined?b:a;
        int sc=score(pb,rot,ng,ph);
        float u=(rng>>8)*(1.0f/16777216.0f);
        int accept=(np<=10) && (sc>=cur || u<native_exp((sc-cur)/fmax(0.03f,temp)));
        if(accept){cur=sc;pairs=np;}
        else{P(a)=x;P(x)=a;P(b)=y;P(y)=b;}
    }
    local int final[NT];
    final[lid]=cur;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(lb<26){
        int top=lid;
        for(int i=lid+32;i<lid+32*REPS;i+=32)if(final[i]>final[top])top=i;
        out+=32*(loc*26+lb);
        *((global int*)out)=final[top];
        pb=boards+top*4;
        for(int i=0;i<26;++i)out[i+4]=P(i);
    }
}
