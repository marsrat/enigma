"""Compare multiple plugboard outcomes at fixed physical rotor settings.
For each outcome compute the best (8*matches - known length) in each
class of crib without modifying the ciphertext or the raw reading.
Only use these values for selection. Coverage counts include no claims
of decryptions. Validate the C routine against explicit machine outputs.
"""
from rank import *
from search import sha
import pattern
api=C.CDLL(str(ROOT/'build/terms.dll')).term_search
api.argtypes=[C.c_int]*4+[C.c_void_p]*10;api.restype=None
def masks(ct,source):
    forms=pattern.patterns(source);n=len(ct);assert 0<n<=64
    spec=collections.defaultdict(list)
    for name,hi,items,bins in forms:
        for s in items:
            if len(s)>n:continue
            for a in range(min(n-len(s),hi)+1):
                v=s.rjust(a+len(s),'.').ljust(n,'.')
                v=''.join(ch if x!='-' else '.' for ch,x in zip(v,ct))
                if len(v)-v.count('.')<7:continue
                spec[name].append(v)
    ends=[];queries=[]
    for g,x in spec.items():
        spec[g]=list(dict.fromkeys(x))
        queries.extend(spec[g]);ends.append(len(queries))
    b=np.full((len(queries),64),254,'u1')
    for j,x in enumerate(queries):b[j,:n]=[ABC.index(c) if c in ABC else 254 for c in x]
    assert ends and len(queries)>0 and min(ends)>0
    return spec,(b,(b<26).sum(1,dtype='i2'),np.array(ends,'i4'))
def calc(w,ct,ids,raw,params,ref='B'):
    p,lanes,width=raw.shape;g=len(params[-1]);n=len(ct)
    assert 1<=lanes<=255 and width==32 and raw.dtype==np.uint8 and len(ids)==p and ids.dtype==np.int32
    t=np.array([ABC.index(x) if x in ABC else 26 for x in ct],'u1')
    out=np.empty((p,lanes,g),'i2');times=np.empty((p,lanes),'u1')
    api(p,lanes,n,g,*ptr(ids,raw,schedules(n)[0],scrambler(w,ref),t,*params,out,times))
    assert np.all(times.sum(1)==lanes)
    return out,times
def test():
    rng=np.random.default_rng(718107);cnt=checks=0
    for t,form in [('KLJBO','k-late-matches.txt'),('EHSTQ','bridge-matches.txt')]:
        ct=messages()[t]['ct'];n=len(ct);spec,terms=masks(ct,form)
        p=142
        for w,refl in [('513','B'),('451','C')]:
            lanes=8
            ids=rng.integers(len(schedules(n)[0])*17576,size=p,dtype='i4')
            raw=np.zeros((p,lanes,32),'u1')
            for row in raw.reshape((-1,32)):
                row[4:30]=board(letters(rng.permutation(26)[:2*rng.integers(7,11)]))
            raw[:,2]=raw[:,0];raw[:,4]=raw[:,2];raw[:,6]=raw[:,3]
            v,c=calc(w,ct,ids,raw,terms,refl)
            assert np.all(c==[3,1,0,2,0,1,0,1]) and np.all(v[c==0]==-30000)
            pt=decipher(w,ct,ids.repeat(lanes),raw.reshape((-1,32))[:,4:30].copy(),refl)
            B,pen,stops=terms
            for j,k in enumerate(range(0,len(pt),46)):
                a,b=divmod(k,lanes)
                if not c[a,b]:continue
                txt=strpt(pt[k])
                assert txt==plain(w,int(ids[a]),plugs(raw[a,b,4:30]),ct,refl)
                for i,words in enumerate(spec.values()):
                    truth=max(8*sum(x==y for x,y in zip(txt,s))-(len(s)-s.count('.')) for s in words)
                    assert truth==v[a,b,i]
                    checks+=len(words)
            for j,y in enumerate(np.split(B[:,:n],stops[:-1])):
                for i in range(p):
                    inds=i*lanes+np.flatnonzero(c[i])
                    truth=(8*np.sum(pt[inds,None,:]==y,axis=2)-np.sum(y<26,axis=1)).max(1)
                    assert np.all(v[i,c[i]>0,j]==truth)
                    cnt+=len(y)*len(inds)
    print(cnt,'vector comparisons and',checks,'direct letter comparisons, B and C, with and without erasures. All agree.')
if __name__=='__main__':test()

