// Fragment of an OpenCL program with the board layout of sa.cl.
// We choose potential slide centers using only known ciphertext slots.
// Most iterations propose a lead to improve the three triples at one
// site. Self-steckering and modifying the other contact may also change
// this site, so we always recompute the complete objective.
#define TR(x,y,z) ng[(x)*676+(y)*26+(z)]
#define LC(a,b,c,d,e) (TR(a,b,c)+TR(b,c,d)+TR(c,d,e))
#define CY(i) ((uint)cc[(i)])
#define READ(i) ((int)P(rot[26*(i)+P(CY(i))]))
#define PICK32(v,n) (((v)>>16)*(n)>>16)
constant uchar cc[LEN]={// CIPHERTEXT
};
constant uchar places[NS]={// POSITIONS
};
inline uint guided(local const uchar *pb,local const uchar *rot,
                   TABLE const uchar *ng,uint rng,int *aa,int *bb) {
    int i,l,m,x,y,z;
    rng=rnd(rng);
    i=places[PICK32(rng,NS)];
#if GM&128
    int a=READ(i-2),b=READ(i-1),c=READ(i),d=READ(i+1),e=READ(i+2);
    int f=READ(i+3),g=READ(i+4),h=READ(i+5);
    int u=TR(a,b,c),v=TR(b,c,d),w=TR(c,d,e);
    int r=TR(d,e,f),s=TR(e,f,g),t=TR(f,g,h);
    int j=0,worst=u+v+w;
    int sc=v+w+r;
    if(sc<worst){worst=sc;j=1;}
    sc=w+r+s;
    if(sc<worst){worst=sc;j=2;}
    sc=r+s+t;
    if(sc<worst){worst=sc;j=3;}
#if GM&1024
    int jj=READ(i+6),kk=READ(i+7),ll=READ(i+8),mm=READ(i+9);
    int r6=TR(g,h,jj),r7=TR(h,jj,kk),r8=TR(jj,kk,ll),r9=TR(kk,ll,mm);
    sc=s+t+r6;
    if(sc<worst){worst=sc;j=4;}
    sc=t+r6+r7;
    if(sc<worst){worst=sc;j=5;}
    sc=r6+r7+r8;
    if(sc<worst){worst=sc;j=6;}
    sc=r7+r8+r9;
    if(sc<worst){worst=sc;j=7;}
    if(j>=4){
        j-=4;i+=4;a=e;b=f;c=g;d=h;e=jj;f=kk;g=ll;h=mm;
    }
#endif
    l=j<2?(j?b:a):(j==2?c:d);m=j<2?(j?c:b):(j==2?d:e);
    x=j<2?(j?d:c):(j==2?e:f);y=j<2?(j?e:d):(j==2?f:g);
    z=j<2?(j?f:e):(j==2?g:h);
    i+=j;
#else
    l=READ(i-2);m=READ(i-1);x=READ(i);y=READ(i+1);z=READ(i+2);
#if GM&2
    int worst=LC(l,m,x,y,z);
    #pragma unroll
    for(int j=0;j<((GM&1024)?7:3);++j){
        rng=rnd(rng);
        int q=places[PICK32(rng,NS)];
        int a=READ(q-2),b=READ(q-1),c=READ(q),d=READ(q+1),e=READ(q+2);
        int value=LC(a,b,c,d,e);
        if(value<worst){worst=value;i=q;l=a;m=b;x=c;y=d;z=e;}
    }
#endif
#endif
    rng=rnd(rng);
    int want=PICK32(rng,26);
    int best=LC(l,m,want,y,z);
    #pragma unroll
    for(int h=0;h<((GM&4096)?15:(GM&2048)?7:3);h++){
        rng=rnd(rng);
        int letter=PICK32(rng,26),q=LC(l,m,letter,y,z);
        if(q>best){want=letter;best=q;}
    }
    int left=(rng&4)?P(x):CY(i);
    int right=(rng&4)?want:rot[26*i+P(want)];
    // The fallback is a legal random second endpoint.
    rng=rnd(rng);
    int other=PICK32(rng,25);other+=other>=left;
    *aa=left;*bb=(left==right)?other:right;
    return rng;
}
inline int rescore(local const uchar *pb,local const uchar *rot,
                   global const uchar *ng){
    int a,b,c,s=0;
    // QUAD
    return s;
}
