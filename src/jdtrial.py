"""Known-truth header + alignment tests, using dtrial's deletions.
Recompute the encrypted indicator, including when it was garbled. The
correct message start is supplied. Only the board and gaps are hidden.
"""
from dtrial import *
api=C.CDLL(str(ROOT/'build/jdrift.dll')).jd
api.argtypes=f.argtypes[:-2]+[i,i,v,v];api.restype=None
def jobset(seed):
    control=json.loads((ROOT/'data/controls.json').read_text())
    for k,w,idx,rot,c,ct,b in dataset(seed):
        m=control[k];g,enc=m['ind'].split()
        e=crypt(w,m['ring'],g,m['plug'],m['st'])
        hr=scrambler(w)[rows(index(w,m['ring'],g,3),3)]
        packed=np.r_[c,num(e+m['st'])].astype('u1')
        yield k,w,idx,np.vstack([rot,hr]),packed,ct,b,int(e==enc)
def testone(job,ng,mu,temp,reps,steps,seed,bonus,period):
    k,w,idx,rot,c,ct,b,_=job;n=len(ct)
    sc=np.empty(reps,'i4');bs=np.empty((reps,26),'u1')
    api(c.ctypes.data,rot.ctypes.data,n,ng.ctypes.data,steps,reps,temp,.15,seed,mu,bonus,period,sc.ctypes.data,bs.ctypes.data)
    q,pt=solve(w,np.full(reps+1,idx,'i4'),np.vstack([bs,b]),ct,ng,mu)
    vr=rot[-3:];de=bs[np.arange(reps)[:,None],vr[np.arange(3),bs[:,c[n:n+3]]]]
    hd=(de==c[n+3:]).sum(1)
    assert np.array_equal(sc,q[:-1,0]+100000*hd)
    return k,sc,(bs==b).sum(1),q[-1,0]
def run(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    (d/'settings.json').write_text(json.dumps(vars(a),indent=2))
    jobs=list(jobset(a.seed));print(now(),len(jobs),'controls',sum(r[-1] for r in jobs),'original indicators',flush=True)
    until=dt.datetime.fromisoformat(a.until).timestamp()
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for mode in a.modes:
            name,mu,bonus,period=mode.split(',');mu,bonus,period=map(int,(mu,bonus,period))
            ng=get(name)
            for temp in a.temps:
                if time.time()>until or (d/'STOP').exists():return
                dest=d/f'{mode}_{temp}.npz'
                if dest.exists():continue
                t=time.time()
                jobs2=[pool.submit(testone,x,ng,mu,temp,a.reps,a.steps,a.seed+931271*j,bonus,period) for j,x in enumerate(jobs)]
                k,sc,b,s=map(np.asarray,zip(*(x.result() for x in jobs2)))
                np.savez(dest,k=k,sc=sc,b=b,target=s)
                each=b.reshape(len(b),-1,a.batch);grp=sc.reshape(each.shape)
                top=np.take_along_axis(each,grp.argmax(2)[:,:,None],axis=2)[:,:,0]
                print(now(),mode,temp,round(time.time()-t,2),'seconds',round((top==26).sum()/top.shape[1],2),'exact',round((top>=21).sum()/top.shape[1],2),'near',round(np.mean(b==26),4),'per try',round(np.mean(sc>=300000),3),'header',flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('tag')
    p.add_argument('--modes',nargs='+',default=['old,93,300,8','n-.17-.36-.15-.17-.08-28-.3,102,260,8','n-.17-.36-.15-.17-.08-28-.3,102,310,4'])
    p.add_argument('--temps',type=int,nargs='+',default=[123,142,160])
    p.add_argument('--reps',type=int,default=24);p.add_argument('--batch',type=int,default=6)
    p.add_argument('--steps',type=int,default=7200);p.add_argument('--seed',type=int,default=91811)
    p.add_argument('--threads',type=int,default=2);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    run(p.parse_args())
