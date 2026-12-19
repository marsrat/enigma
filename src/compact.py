"""Lossless terminal plugboard archive for jointlanes.py.
Packed files are [number of settings, restarts] little-endian u64 .npy.
Enumerate physical settings in the exact order from jsearch.enumerated.
The cable map and number of matches to the indicator are lossless.
Scores and plaintext are recomputable from the recorded inputs.
"""
from paths import *
import ctypes as C,sys
api=C.CDLL(str(ROOT/'build/compact.dll'))
for f in [api.packall,api.unpackall]:
    f.argtypes=[C.c_int,C.c_void_p,C.c_void_p];f.restype=C.c_int
def pack(raw):
    assert raw.dtype==np.uint8 and raw.shape[-1]==32 and raw.flags.c_contiguous
    x=np.empty(raw.shape[:-1],'<u8')
    k=api.packall(x.size,raw.ctypes.data,x.ctypes.data)
    if k:raise ValueError(('bad plugboard at 1-based index',k))
    return x
def unpack(x):
    assert x.dtype==np.dtype('<u8') and x.flags.c_contiguous
    y=np.empty(x.shape+(26,),'u1')
    k=api.unpackall(x.size,x.ctypes.data,y.ctypes.data)
    if k:raise ValueError(('invalid code at 1-based index',k))
    return y
def save(d,w,raw):
    z=pack(raw);n=len(z)
    for off in range(0,n,32768):
        sl=slice(off,off+32768)
        assert np.array_equal(unpack(z[sl]),raw[sl,:,4:30])
        assert np.array_equal(z[sl]>>56,raw[sl,:,:4].view('<i4')[:,:,0]//100000)
    out=d/'terminal';out.mkdir(exist_ok=True)
    tmp=out/(w+'.tmp.npy');np.save(tmp,z,allow_pickle=False)
    tmp.replace(out/(w+'.npy'))
def inspect(tag,w):
    import argparse,jsearch,rank,peer,anchor
    d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text())
    data=np.load(d/'terminal'/(w+'.npy'),mmap_mode='r')
    phys,nr=jsearch.enumerated(argparse.Namespace(**cfg))
    winners=cfg.get('archive_winners',False)
    assert data.shape==(len(phys),1 if winners else cfg['reps'])
    ct=cfg['ct']+('--' if winners else '');n=len(ct);uniq=len(cfg['choices'])
    q=0
    with np.load(d/(w+'.npz')) as z:
        mapidx=np.full(uniq*17576,-1,'i4');mapidx[phys]=np.arange(len(phys))
        which=mapidx[z['physical']];assert np.all(which>=0)
        encoded=data[which,0 if winners else z['lane']]
        assert np.array_equal(encoded>>56,z['score']//100000)
        assert np.array_equal(unpack(encoded),z['boards']);q=len(encoded)
    check=0
    for ix in np.unique(np.linspace(0,len(data)-1,43,dtype=int)):
        st,r=anchor.setting(phys[ix],cfg['choices'])
        for j,b in enumerate(unpack(data[ix])):
            g,e=cfg['ind'].split()
            observed=external(w,r,g,plugs(b),e,cfg['ref'])
            assert sum(x==y for x,y in zip(observed,st))==int(data[ix,j])>>56
            assert plain(w,index(w,r,st,n),plugs(b),ct,cfg['ref'])==external(w,r,st,plugs(b),ct,cfg['ref'])
            check+=1
    print(w,'all',q,'saved boards agree with compact archive;',check,'independent replay samples',flush=True)
def test():
    rng=np.random.default_rng(461205);total=0
    for k in range(11):
        n=11003;raw=np.zeros((n,32),'u1')
        p=np.tile(np.arange(26,dtype='u1'),(n,1))
        r=rng.permuted(p,axis=1);r[0]=np.arange(26);r[1]=np.r_[np.arange(13),np.arange(13,26)][::-1]
        for i in range(k):
            x,y=r[:,2*i],r[:,2*i+1]
            p[np.arange(n),x]=y;p[np.arange(n),y]=x
        raw[:,4:30]=p;raw[:,30]=k
        sc=rng.integers(0,400000,size=n,dtype='i4')
        raw[:,:4]=sc.view('u1').reshape(n,4);z=pack(raw)
        assert np.array_equal(unpack(z),p) and np.array_equal(z>>56,sc//100000)
        total+=n
    print(total,'lossless board and indicator count roundtrips on 0..10 pairs.')
if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:
        for w in sys.argv[2:]:inspect(sys.argv[1],w)

