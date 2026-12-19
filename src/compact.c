/* Lossless archive of ALL terminal Enigma switchboards from a search.
   Bits 0..25 mark fixed letters. Encode the ordered mate of the first
   remaining letter in mixed radix with bases 2n-1,2n-3,...,1.
   19!! = 654729075 < 2^30. Bits 56..57 are indicator agreements. */
#include <stdint.h>
#include <string.h>
typedef uint8_t U;
typedef uint32_t W;
typedef uint64_t L;
#define MASK ((1u<<26)-1u)
__declspec(dllexport) int packall(int count,const U *raw,L *data){
    for(int k=0;k<count;k++,raw+=32){
        const U *p=raw+4;W m=0,code=0,mul=1;int val;
        memcpy(&val,raw,4);
        for(int i=0;i<26;i++){
            if(p[i]>=26 || p[p[i]]!=i)return k+1;
            m|=(p[i]!=i)<<i;
        }
        int n=__builtin_popcount(m);
        if(n>20||(n&1)||n!=2*raw[30]||val<0||val>=400000)return k+1;
        W fixed=MASK^m;
        while(m){
            int i=__builtin_ctz(m);m&=m-1;
            int j=p[i];W bit=1u<<j;
            code+=mul*__builtin_popcount(m&(bit-1));
            mul*=n-1;n-=2;m^=bit;
        }
        data[k]=fixed+((L)code<<26)+((L)(val/100000)<<56);
    }
    return 0;
}
__declspec(dllexport) int unpackall(int count,const L *data,U *pb){
    for(int k=0;k<count;k++,pb+=26){
        L x=data[k];W m=MASK^((W)x&MASK),c=(W)(x>>26)&0x3fffffffu;
        int n=__builtin_popcount(m);
        if(n>20||(n&1)||(x>>58))return k+1;
        for(int i=0;i<26;i++)pb[i]=i;
        while(m){
            int i=__builtin_ctz(m);m&=m-1;
            int u=c%(n-1);c/=(n-1);n-=2;
            W t=m;while(u-->0)t&=t-1;
            int j=__builtin_ctz(t);m^=1u<<j;
            pb[i]=j;pb[j]=i;
        }
        if(c)return k+1;
    }
    return 0;
}

