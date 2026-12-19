"""Build a four-letter model by matching 1941 three-letter margins.
The model never trains on recovered target or control strings. It
combines a general German 4-gram prior and a separate field dictionary.
Both modern words and the place vocabulary are imperfect (and the
latter partly overlaps known controls). Scores are test statistics.
"""
from gram import *
import ctypes as C
@functools.lru_cache(1)
def general():
    fn=ROOT/'data/models/general-4.npy'
    if fn.exists():return np.load(fn)
    v=np.zeros(26**4,'f8')
    for line in (ROOT/'sources/torognes-german_quadgrams.txt').read_text().splitlines():
        s,f=line.split()
        if not len(s)==4 or not all(c in ABC for c in s):continue
        a,b,c,d=num(s);v[((a*26+b)*26+c)*26+d]=float(f)
    v=norm(v.reshape((26,)*4))
    np.save(fn,v);return v
def pack(a):return np.clip(np.rint(a+105),0,255).astype('u1')
def make(e=.15,discount=.38,uniweight=.15,field=.22,generalwt=.50,indep=.28,scale=25,extra=.18,quadwt=1.0):
    # 1941 marginal model smoothed with a mixture of back-off and
    # approximate word counts. Keep general-language Q rare in the prior
    # only. The margins restore Q, X and other service conventions.
    bi,tri=counts()
    u=norm((bi.sum(0)+bi.sum(1))*.5+1)
    b=norm(norm(bi)+.018*np.outer(u,u)+.08*corpus(2))
    p=norm(b[:,:,None]*b[None,:,:]/u[None,:,None])
    q=norm(norm(tri)+.12*p+.11*corpus(3))
    m=norm(q[:,:,:,None]*q[None,:,:,:]/np.maximum(b[None,:,:,None],1e-8))
    r=norm(indep*m+generalwt*general()+field*corpus(4))
    # Scale both marginal distributions, allowing approximate boundary
    # inconsistencies due to short documents, abbreviation and padding.
    for j in range(4):
        r*=np.power(q/r.sum(3),.86)[:,:,:,None]
        r*=np.power(q/r.sum(0),.86)[None,:,:,:]
        r=norm(r)
    r=corrupt(r,e);q=corrupt(q,e);b=corrupt(b,e);u=corrupt(u,e)
    l1,l2,l3,l4=(np.log(a*a.size) for a in (u,b,q,r))
    s3=l3-discount*(l2[None,:,:]+l2[:,:,None])+uniweight*(l1[:,None,None]+l1[None,:,None]+l1[None,None,:])/3
    s3+=extra*np.maximum(0,l3-3.0)
    s4=l4-discount*(l3[None,:,:,:]+l3[:,:,:,None])+uniweight*(l1[:,None,None,None]+l1[None,:,None,None]+l1[None,None,:,None]+l1[None,None,None,:])/4
    s4+=.75*extra*np.maximum(0,l4-4.0)
    s4=quadwt*s4+(1-quadwt)*.5*(s3[None,:,:,:]+s3[:,:,:,None])
    s2=l2*max(.5,1.-discount)+.25*(l1[:,None]+l1[None,:])
    return pack(np.r_[s4.ravel(),s3.ravel(),s2.ravel()]*scale)
@functools.lru_cache(None)
def table(name):
    fn=ROOT/'data/models'/(name+'.npy')
    if not fn.exists():
        z=make(*map(float,name.split('-')[1:]))
        np.save(fn,z)
    a=np.load(fn);assert a.size==456976+18252
    return a
def check(s,t):
    total=0
    for st in s.split('-'):
        z=num(st)
        if len(z)>=2:total+=int(t[456976+17576+26*z[0]+z[1]])
        if len(z)>=3:total+=int(t[456976+676*z[0]+26*z[1]+z[2]])
        for a,b,c,d in zip(z,z[1:],z[2:],z[3:]):
            total+=int(t[((26*a+b)*26+c)*26+d])
    return total
def patch():
    import trial
    f=C.CDLL(str(ROOT/'build/qtrial.dll')).qanneal
    f.argtypes=trial.f.argtypes;f.restype=None
    trial.f=f;trial.get=table;trial.checkscore=check
if __name__=='__main__':
    import trial,sys
    patch()
    if sys.argv[1]=='prep':
        for name in sys.argv[2:]:
            z=table(name);print(name,z.mean(),z.std())
    else:
        import argparse
        p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('models')
        p.add_argument('--temps',type=int,nargs='+',default=[65,90,115])
        p.add_argument('--modes',type=int,nargs='+',default=[0,3])
        p.add_argument('--n',type=int,default=52);p.add_argument('--reps',type=int,default=32)
        p.add_argument('--batch',type=int,default=16);p.add_argument('--steps',type=int,default=8300)
        p.add_argument('--threads',type=int,default=4);p.add_argument('--seed',type=int,default=2241)
        p.add_argument('--neg',type=int,default=1);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
        trial.run(p.parse_args())

