"""Compare stochastic search variants on real reference messages. 
Sample a 52-character window from each, test no correct key guesses
except for precomputed rotor rows. No holes or inferred missing letters.
For a fair negative sample run the same optimizer displaced from truth.
"""
import concurrent.futures as cf
from gram import *
import ctypes as C,sys,time,datetime as dt,argparse,collections
from search import checkscore
f=C.CDLL(str(ROOT/'build/satrial.dll')).anneal
v=C.c_void_p;i=C.c_int;u=C.c_uint;fl=C.c_float
f.argtypes=[v,v,i,v,i,i,fl,fl,u,i,v,v];f.restype=None
def dataset(n=52,seed=41,alt=1):
    rng=np.random.default_rng(seed)
    data=json.loads((ROOT/'data/controls.json').read_text())
    for k,t in data.items():
        ct=t['ct'];w=t['w']
        if len(ct)<min(n,45):continue
        size=min(n,len(ct));starts=[j for j in range(len(ct)-size+1) if '-' not in ct[j:j+size]]
        if not starts:continue
        o=int(rng.choice(starts));idx=index(w,t['ring'],t['st'],len(ct))
        row=rows(idx,len(ct))[o:o+size]
        codes=np.array(num(ct[o:o+size]),'u1');b=np.array(board(t['plug']),'u1')
        truth=t['pt'][o:o+size]
        for a in range(alt+1):
            rot=scrambler(w)[row if not a else (row+int(rng.integers(128,17400)))%17576].copy()
            if not a:assert letters(b[rot[np.arange(size),b[codes]]])==truth
            yield k,o,codes,rot,truth,b,a
def attempt(job,ng,reps,steps,temp,seed,mode):
    k,o,c,r,pt,b,a=job;n=len(c);sc=np.empty(reps,'i4');bs=np.empty((reps,26),'u1')
    f(c.ctypes.data,r.ctypes.data,n,ng.ctypes.data,steps,reps,temp,.15,seed,mode,sc.ctypes.data,bs.ctypes.data)
    yp=bs[np.arange(reps)[:,None],r[np.arange(n),bs[:,c]]]
    assert checkscore(letters(yp[0]),ng)==sc[0]
    match=(yp==num(pt)).sum(axis=1);plug=(bs==b).sum(axis=1)
    return k,o,n,a,checkscore(pt,ng),sc,match,plug
def now():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def run(a):
    global f
    if getattr(a,'guided',False):
        g=C.CDLL(str(ROOT/'build/gtrial.dll')).guide
        g.argtypes=f.argtypes;g.restype=None
        f=g
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    end=dt.datetime.fromisoformat(a.until).timestamp()
    jobs=list(dataset(a.n,a.seed,a.neg))
    print(now(),len(jobs),'windows including negatives',a,flush=True)
    (d/'settings.json').write_text(json.dumps(vars(a),indent=2))
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for name in a.models.split(','):
            ng=get(name)
            for mode in a.modes:
                for temp in a.temps:
                    if time.time()>=end or (d/'STOP').exists():return
                    fname=d/f'{name}_m{mode}_t{temp}.npz'
                    if fname.exists():continue
                    t=time.time()
                    futures=[pool.submit(attempt,job,ng,a.reps,a.steps,temp,a.seed+763821*j,mode) for j,job in enumerate(jobs)]
                    rows=[z.result() for z in futures]
                    k,o,n,alt,s,sc,match,plug=map(np.asarray,zip(*rows))
                    np.savez(fname,k=k,o=o,n=n,alt=alt,s=s,sc=sc,match=match,plug=plug)
                    yes=alt==0;neg=alt!=0
                    batch=a.batch
                    M=match[yes].reshape(sum(yes),-1,batch);S=sc[yes].reshape(M.shape)
                    best=np.take_along_axis(M,S.argmax(-1)[...,None],-1)[...,0]
                    L=n[yes,None]
                    exact=(best==L).sum()/best.shape[1]
                    near=(best>.72*L).sum()/best.shape[1]
                    anynear=(M.max(axis=-1)>.72*L).sum()/best.shape[1]
                    anyexact=(M.max(axis=-1)==L).sum()/best.shape[1]
                    posrate=((match[yes]/L)>.85).mean()
                    perf='-'
                    if a.neg:
                        normneg=(sc[neg]/(n[neg,None]-1)).reshape(sum(neg),-1,batch).max(-1)
                        perf=round(float((s[yes]/(n[yes]-1)>np.quantile(normneg,.90)).mean())*100,1)
                    print(now(),name,mode,temp,round(time.time()-t,2),int(yes.sum()),f'{exact:.2f} exact, {near:.2f} near, {anynear:.2f} any-near, {anyexact:.2f} any-exact, {posrate:.4f} rates, {perf} above null p90',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('models')
    p.add_argument('--temps',type=int,nargs='+',default=[70,100,135])
    p.add_argument('--modes',type=int,nargs='+',default=[0])
    p.add_argument('--n',type=int,default=52);p.add_argument('--reps',type=int,default=32)
    p.add_argument('--batch',type=int,default=16);p.add_argument('--steps',type=int,default=8300)
    p.add_argument('--threads',type=int,default=5);p.add_argument('--seed',type=int,default=2241)
    p.add_argument('--neg',type=int,default=1);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    p.add_argument('--guided',action='store_true')
    run(p.parse_args())
