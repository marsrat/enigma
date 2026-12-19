// Rotor positions in the encrypted 3-letter indicator and in the message
// are computed from separate initial displays but one physical day key.
// The start itself is a hypothesis encoded in settings, never inferred
// simply by finding that these indicator equations can be made to fit.
inline uint rnd(uint x) { x ^= x<<13; x ^= x>>17; return x^(x<<5); }
inline int mod26(int x){return x>=26 ? x-26 : x;}
#define P(x) pb[(((x)&(~3))*NT)+((x)&3)]
// GUIDANCE
inline int total(local const uchar *pb,local const uchar *rot,TABLE const uchar *ng){
    int a,b,c,s=0;
    // BODY
    return s;
}
inline int head(local const uchar *pb,local const uchar *rot,int3 start){
    return (P(rot[26*LEN+P(E0)])==start.s0)
         + (P(rot[26*(LEN+1)+P(E1)])==start.s1)
         + (P(rot[26*(LEN+2)+P(E2)])==start.s2);
}
__attribute__((reqd_work_group_size(NT,1,1)))
kernel void sa(global const uchar *restrict base,global const uint *restrict settings,
               global const uchar *restrict gng, global uchar *restrict out,
               uint begin, uint seed, int steps, float temp, float endtemp){
    int lid=get_local_id(0);
    int loc=get_global_id(0)/REPS;
    uint id=settings[begin+loc];
    global const uchar *disp=((global const uchar*)(settings+TOTAL))+(id/17576)*(LEN+4)*3;
    // Each address encodes the NEGATIVE ring offsets. disp gives
    // post-step windows of the body and header, plus the proposed start.
    uint core=id%17576;
    int l=core/676,m=(core/26)%26,r=core%26;
    int3 start=convert_int3(vload3(LEN+3,disp));
    local uchar perm[(NT/REPS)*(LEN+3)*26];
    local uchar *rot=perm+(lid/REPS)*(LEN+3)*26;
    local uchar boards[NT*28];
    local uchar *pb=boards+lid*4;
#if TL
    local uchar ng[18252];
    for(int i=lid;i<4563;i+=NT)((local uint*)ng)[i]=((global const uint*)gng)[i];
#else
    global const uchar *ng=gng;
#endif
    for(int i=lid%REPS;i<(LEN+3)*26;i+=REPS) {
        int h=i/26;
        int row=(mod26(l+disp[3*h])*26+mod26(m+disp[3*h+1]))*26+mod26(r+disp[3*h+2]);
        rot[i]=base[26*row+i%26];
    }
    for(int i=0;i<26;i++)P(i)=i;
    barrier(CLK_LOCAL_MEM_FENCE);
    uint rng=(id*0x9E3779B9u+(lid%REPS)*0xD1B54A35u+seed);
    rng=(rng^(rng>>16))*0x7FEB352Du; rng=(rng^(rng>>15))*0x846CA68Bu; rng^=rng>>16;
    rng=rng?rng:1;
    int pairs=0,cur=total(pb,rot,ng);
    int last=head(pb,rot,start);
    float dT=(endtemp-temp)/steps;
    for(int k=0;k<steps;k++,temp+=dT) {
        rng=rnd(rng);
        int a=((rng&65535)*26)>>16, b=((rng>>16)*25)>>16;
        b+=b>=a;
        if(k%PERIOD==0){
            int h=((rng>>16)*3)>>16;
            int c=h==0?E0:h==1?E1:E2;
            int v=h==0?start.s0:h==1?start.s1:start.s2;
            local const uchar *row=rot+26*(LEN+h);
            if(rng&4){a=row[P(c)];b=v;}else{a=c;b=row[P(v)];}
            if(a==b)b=P(a);
            if(a==b||P(a)==b){
                rng=rnd(rng);a=((rng&65535)*26)>>16;b=((rng>>16)*25)>>16;b+=b>=a;
            }
        }
#if GM
        else if(k&3)rng=guided(pb,rot,ng,rng,&a,&b);
#endif
        int x=P(a),y=P(b);
        rng=rnd(rng);
        int joined=(x==b);
        int both=(x!=a && y!=b && !joined);
        int reconnect=(both && (rng&1));
        int np=pairs+1-(x!=a)-(y!=b)+reconnect;
        P(x)=reconnect?y:x;P(y)=reconnect?x:y;
        P(a)=joined?a:b;P(b)=joined?b:a;
        int sc=total(pb,rot,ng);
        int m=head(pb,rot,start);
        int delta=sc-cur+(m-last)*BONUS;
        float u=(rng>>8)*(1.0f/16777216.0f);
        int accept=(np<=10) && (delta>=0 || u<native_exp(delta/fmax(0.03f,temp)));
        if(accept){cur=sc;pairs=np;last=m;}
        else{P(a)=x;P(x)=a;P(b)=y;P(y)=b;}
    }
    // Header-then-quad ordering. No lead-count bonus at this stage.
    local int final[NT];
    int value=rescore(pb,rot,gng+18252);
    final[lid]=last*100000+value;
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
