"""Estimate actual hit rates under two unknown additional deletions.
A control retains its transmission errors. Insert two more observed
erasures into the shortened version, at RXPSB's recorded holes if long
enough. The goal is the complete board, not merely close alignment."""
import ctypes as C,sys,concurrent.futures as cf
from gram import *
from drift import solve,now
import argparse,time,datetime as dt
f=C.CDLL(str(ROOT/'build/dtrial.dll')).danneal
v=C.c_void_p;i=C.c_int;u=C.c_uint;fl=C.c_float
f.argtypes=[v,v,i,v,i,i,fl,fl,u,i,v,v];f.restype=None
def dataset(seed=827):
    rng=np.random.default_rng(seed);d=json.loads((ROOT/'data/controls.json').read_text())
    for k,m in d.items():
        if len(m['ct'])<90:continue
        w=m['w'];ct=m['ct'][:109];n=len(ct)
        if ct.count('-')>7:continue
        idx=index(w,m['ring'],m['st'],n)
        rot=scrambler(w)[rows(idx,n)].copy()
        x,y=sorted(rng.choice(np.arange(3,n-3),2,replace=False))
        obs=list(ct[:x]+ct[x+1:y]+ct[y+1:])
        obs[17]=obs[min(103,n-5)]='-'
        raw=''.join(obs)
        c=np.array([(ABC+'-').index(s) for s in obs],'u1')
        b=np.array(board(m['plug']),'u1')
        yield k,w,idx,rot,c,raw,b
def test(job,ng,mu,temp,reps,steps,seed):
    k,w,idx,rot,c,ct,b=job
    sc=np.empty(reps,'i4');bs=np.empty((reps,26),'u1')
    f(c.ctypes.data,rot.ctypes.data,len(c),ng.ctypes.data,steps,reps,temp,.15,seed,mu,sc.ctypes.data,bs.ctypes.data)
    q,pt=solve(w,np.full(reps+1,idx,'i4'),np.vstack([bs,b]),ct,ng,mu)
    assert np.array_equal(sc,q[:-1,0]),(w,sc,q[:-1,0])
    return k,sc,(bs==b).sum(1),q[-1,0]
def campaign(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    (d/'settings.json').write_text(json.dumps(vars(a),indent=2))
    jobs=list(dataset(a.seed));print(now(),len(jobs),'controls',[r[0] for r in jobs],flush=True)
    until=dt.datetime.fromisoformat(a.until).timestamp()
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for name in a.models.split(','):
            ng=get(name)
            for mu in (a.mu or [90 if name=='old' else 102]):
                for temp in a.temps:
                    if time.time()>until or (d/'STOP').exists():return
                    dest=d/f'{name}_{mu}_{temp}.npz'
                    if dest.exists():continue
                    t=time.time()
                    tasks=[pool.submit(test,x,ng,mu,temp,a.reps,a.steps,a.seed+931271*j) for j,x in enumerate(jobs)]
                    k,sc,b,s=map(np.asarray,zip(*(x.result() for x in tasks)))
                    np.savez(dest,k=k,sc=sc,b=b,target=s)
                    each=b.reshape(len(b),-1,a.batch)
                    grp=sc.reshape(each.shape)
                    top=np.take_along_axis(each,grp.argmax(2)[:,:,None],axis=2)[:,:,0]
                    print(now(),name,mu,temp,round(time.time()-t,2),'seconds',round((top==26).sum()/top.shape[1],2),'exact',round((top>=21).sum()/top.shape[1],2),'near',round(np.mean(b==26),4),'per try',','.join(f'{lab}:{int((row==26).sum())}' for lab,row in zip(k,b) if row.max()==26),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('models')
    p.add_argument('--temps',type=int,nargs='+',default=[90,120,150,180])
    p.add_argument('--mu',type=int,nargs='+')
    p.add_argument('--reps',type=int,default=32);p.add_argument('--batch',type=int,default=4)
    p.add_argument('--steps',type=int,default=5600);p.add_argument('--threads',type=int,default=3)
    p.add_argument('--seed',type=int,default=827);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    campaign(p.parse_args())

