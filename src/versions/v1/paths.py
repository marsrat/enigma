"""Scrambler tables and coverage over different turnover schedules."""
import numpy as np
import functools
from machine import *
@functools.lru_cache(maxsize=4)
def scrambler(wo,ref='B'):
    # Rows indexed by post-step core displacement, LMR, using A = 0.
    x=np.arange(26,dtype='i2')[None,:]
    cores=np.arange(17576,dtype='i4')[:,None]
    z=[(cores//d%26).astype('i2') for d in (676,26,1)]
    for k,o in reversed(list(zip(wo,z))): x=(np.array(WIRES[k],dtype='i2')[(x+o)%26]-o)%26
    x=np.array(WIRES[ref],dtype='i2')[x]
    for k,o in zip(wo,z):x=(np.array(REV[k],dtype='i2')[(x+o)%26]-o)%26
    return x.astype('u1')

@functools.lru_cache(maxsize=10)
def schedules(n):
    # Enumerate all starting windows relative to the turnover notches.
    # Absorb middle/left movement on the *first* press in the effective cores.
    # Members store relative pre-press windows and the absorbed movements.
    spec={}
    for mid,fast in product(range(26),repeat=2):
        m,r=mid,fast
        dl=dm=0;seq=[]
        for i in range(n):
            inc=m==0 or r==0
            dl+=m==0;dm+=inc
            r=(r+1)%26;m=(m+inc)%26
            if not i:l0,m0=dl,dm
            seq.append((dl-l0)*16+(dm-m0))
        spec.setdefault(bytes(seq),[]).append((mid,fast,l0,m0))
    seqs=sorted(spec,key=lambda s:(s[-1]//16, next((i for i,d in enumerate(s) if d%16),26),next((i for i,d in enumerate(s) if d>=16),0)))
    return np.array([list(s) for s in seqs],dtype='u1'),[spec[s] for s in seqs]
def index(wo,ring,start,n):
    s,members=schedules(n); l,m,r=num(start); rl,rm,rr=num(ring)
    for i,ls in enumerate(members):
        for a,b,al,am in ls:
            if (m-NOTCH[wo[1]])%26==a and (r-NOTCH[wo[2]])%26==b:
                return i*17576+((l-rl+al)%26*26+(m-rm+am)%26)*26+(r-rr)%26
    raise ValueError()
def decode(id):
    id=int(id)
    return id//17576,id//676%26,id//26%26,id%26
def rows(id,n):
    q,l,m,r=decode(id)
    st=schedules(n)[0][q].astype('i4')
    return (((l+st//16)%26)*26+(m+st%16)%26)*26+(r+1+np.arange(n))%26
def plain(wo,id,p,ct,ref='B'):
    b=np.array(board(p))
    x=b[num(ct.replace('-','A'))]
    y=b[scrambler(wo,ref)[rows(id,len(ct)),x]]
    return ''.join(ABC[v] if c!='-' else '-' for c,v in zip(ct,y))
def recover(wo,id,p,n,ind,ref='B',errors=0):
    """Exact indicator solutions for a given normalized core path and board."""
    start,enc=ind.split(); g=num(start);ec=num(enc)
    tab=scrambler(wo,ref)
    ix,l,m,r=decode(id)
    B=board(p);out=[]
    gseq=[]
    for i in range(3):
        g=step(wo,g)
        gseq.append(g)
    for a,b,al,am in schedules(n)[1][ix]:
        wm=(a+NOTCH[wo[1]])%26;wr=(b+NOTCH[wo[2]])%26
        rm=(wm-m+am)%26;rr=(wr-r)%26
        for rl in range(26):
            window=((l+rl-al)%26,wm,wr)
            dif=0
            for i,(gl,gm,gr) in enumerate(gseq):
                row=(((gl-rl)%26)*26+(gm-rm)%26)*26+(gr-rr)%26
                dif+=B[tab[row,B[ec[i]]]]!=window[i]
                if dif>errors:break
            else:out.append((letters([rl,rm,rr]),letters(window),dif))
    return out
if __name__=='__main__':
    import random
    rng=random.Random(0x65)
    for n in [20,50,52,55,97,107,167]:
        s,ms=schedules(n)
        print(n,len(s),'distinct schedules,',sum(s[:,-1]<16),'no internal slow step,',sum(map(len,ms)),'window pairs')
        for w in ORDERS:
            ring,st,ind=[''.join(rng.choices(ABC,k=3)) for _ in range(3)]
            p=plugs(board(''.join(rng.sample(ABC,20))));ct=''.join(rng.choices(ABC,k=n))
            id=index(w,ring,st,n)
            assert plain(w,id,p,ct)==crypt(w,ring,st,p,ct)
            assert (ring,st,0) in recover(w,id,p,n,ind+' '+crypt(w,ring,ind,p,st))
    print('420 paths and indicator inversions passed.')

