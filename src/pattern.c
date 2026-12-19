/* Compare a set of up to 64-position hypotheses with precomputed
 * raw machine readings. Aligned Hamming comparison. No auto-correction. */
#include <stdint.h>
#include <string.h>
typedef unsigned char U;
typedef int32_t I;
typedef uint64_t W;
__declspec(dllexport) void pattern(int size,int n,int count,const U *pts,
 const W *masks,const I *known,int offset,int mode,I *out){
 if(n>64||n<=0)return;
 for(int h=0;h<size;h++,pts+=n,out+=4){
    W slots[27]={0};
    for(int i=0;i<n;i++)slots[pts[i]]|=(W)1<<i;
    int best=-9999,which=-1,maxhits=-1,at=-1;
    for(int j=0;j<count;j++){
        const W *b=masks+j*26;
        for(int r=0;r<=offset && known[j*2+1]+r<=n;r++){
            W u=0;
            for(int k=0;k<26;k++)u|=slots[k]&(b[k]<<r);
            int hits=__builtin_popcountll(u),value=hits*100-mode*known[j*2];
            if(value>best){best=value;which=j;maxhits=hits;at=r;}
        }
    }
    out[0]=best;out[1]=which;out[2]=maxhits;out[3]=at;
 }
}
