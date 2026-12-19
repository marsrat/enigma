"""Smoothed field-language trigram score. The training frequency tables
are the ones published by CryptoCellar. This module uses no target or
control decryptions. The file of place names and supply vocabulary is
optional and deliberately not used for the first round of calibration.
"""
import zipfile
from paths import *
from search import loadng
def counts():
    def read(z,name,l):
        a=np.zeros((26,)*l,dtype='f8')
        for line in z.read(name+'Frequency1941.txt').decode('ascii').splitlines():
            s,n=line.split();a[tuple(num(s))]=float(n)
        return a
    with zipfile.ZipFile(ROOT/'sources/1941freq.zip') as z:
        return read(z,'Bigram',2),read(z,'Trigram',3)
def norm(x):return x/x.sum()
def corpus(n,which='field'):
    a=np.zeros((26,)*n,'f8')
    words=list((ROOT/'data/fieldwords.txt').read_text().split())
    for w in words:
        s='X'+w+'X'
        for i in range(len(s)-n+1):
            if set(s[i:i+n]).issubset(ABC):a[tuple(num(s[i:i+n]))]+=1.
    return norm(a)
def corrupt(p,e):
    for i in range(p.ndim):
        p=(1-e)*p+e*p.mean(axis=i,keepdims=True)
    return p
def model(e=.18,discount=.5,uniweight=0,field=0,prior=.06,scale=24,extra=0):
    bi,tri=counts()
    u=norm((bi.sum(0)+bi.sum(1))*.5+1.0)
    b=norm(norm(bi)+.018*np.outer(u,u))
    if field:
        b=norm(b+field*corpus(2))
    p=norm(b[:,:,None]*b[None,:,:]/u[None,:,None])
    q=norm(norm(tri)+prior*p)
    if field:q=norm(q+field*corpus(3))
    u,b,q=(corrupt(a,e) for a in (u,b,q))
    l1,l2,l3=(np.log(a*a.size) for a in (u,b,q))
    # Work with the joint probability minus the overlap shared between
    # successive windows. Discount zero rewards common letters strongly.
    tri=l3-discount*(l2[None,:,:]+l2[:,:,None])+uniweight*(l1[:,None,None]+l1[None,:,None]+l1[None,None,:])/3
    bi=l2*max(.5,1.-discount)+.25*(l1[:,None]+l1[None,:])
    if extra:tri+=extra*np.maximum(0,l3-3.0)
    return np.clip(np.rint(np.r_[tri.ravel(),bi.ravel()]*scale+105),0,255).astype('u1')
@functools.lru_cache(None)
def get(name):
    if name=='old':return loadng()
    if name.startswith('old-'):return loadng(*map(int,name.split('-')[1:]))
    args=list(map(float,name.split('-')[1:]))
    return model(*args)
def publish(names):
    d=ROOT/'data/models';d.mkdir(exist_ok=True)
    for name in names:
        x=get(name)
        print(name,float(x.mean()),float(x.std()),int(x.max()),int(x.min()))
        np.save(d/(name+'.npy'),x)
if __name__=='__main__':
    import sys
    publish(sys.argv[1:])
