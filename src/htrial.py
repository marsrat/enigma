"""Compare Q rescoring and guided proposals with realistic gaps.
Every comparison uses the correct core path. Keep indicators out of this
controlled comparison so a correct plug score is counted even if an
operator transmitted a wrong indicator. See logs for seeds.
"""
from trial import *
from rank import strpt,ptr
import qgram
fn=C.CDLL(str(ROOT/'build/htrial.dll')).guide
fn.argtypes=f.argtypes;fn.restype=None
def quad(allpt,t):
    pts=allpt.astype('i4')
    sc=np.zeros(len(pts),'i4');n=0
    # The same holes in all rows.
    for j in range(pts.shape[1]):
        if pts[0,j]==26:n=0;continue
        n+=1
        if n==1:ix=pts[:,j];continue
        ix=(ix%17576)*26+pts[:,j]
        sc+=t[ix+([0,0,456976+17576,456976][n] if n<4 else 0)]
    return sc
def attempt2(job,ng,q,reps,steps,temp,seed,mode,holes):
    k,o,c,r,pt,b,a=job;n=len(c)
    sc=np.empty(reps,'i4');bs=np.empty((reps,26),'u1')
    missing=np.array([i in holes for i in range(n)])
    ct=c.copy();ct[missing]=26
    fn(*ptr(ct,r),n,ng.ctypes.data,steps,reps,temp,.15,seed,mode+8192,*ptr(sc,bs))
    pp=bs[np.arange(reps)[:,None],r[np.arange(n),bs[:,c]]]
    pp[:,missing]=26
    truth=np.array(num(pt),'u1');truth[missing]=26
    qs=quad(pp,q)
    for ix in [0,int(sc.argmax()),int(qs.argmax())]:
        text=strpt(pp[ix])
        assert checkscore(text,ng)==sc[ix] and qgram.check(text,q)==qs[ix]
    match=(pp==truth).sum(1)-sum(missing);plug=(bs==b).sum(axis=1)
    return k,o,n-sum(missing),a,sc,qs,match,plug
def compare(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    end=dt.datetime.fromisoformat(a.until).timestamp()
    jobs=list(dataset(a.n,a.seed,a.neg))
    print(now(),len(jobs),'windows including negatives',a,flush=True)
    (d/'settings.json').write_text(json.dumps(vars(a),indent=2))
    q=qgram.table('q-.22-.36-.1-.24-.38-.38-25-.15')
    holes={i-1 for i in a.holes}
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for name in a.models.split(','):
            ng=get(name)
            for mode in a.modes:
                for temp in a.temps:
                    if time.time()>=end or (d/'STOP').exists():return
                    path=d/f'{name}_m{mode}_t{temp}.npz'
                    if path.exists():continue
                    t=time.time()
                    fs=[pool.submit(attempt2,row,ng,q,a.reps,a.steps,temp,a.seed+i*348677,mode,holes) for i,row in enumerate(jobs)]
                    k,o,n,alt,sc,qs,match,pl=map(np.asarray,zip(*(f.result() for f in fs)))
                    np.savez(path,k=k,o=o,n=n,alt=alt,sc=sc,qs=qs,match=match,plugs=pl)
                    good=alt==0
                    scores=[]
                    M=match[good].reshape(sum(good),-1,a.batch);P=pl[good].reshape(M.shape)
                    for rank in (sc,qs,sc+qs):
                        idx=rank[good].reshape(M.shape).argmax(-1)[...,None]
                        win=np.take_along_axis(M,idx,-1)[...,0]
                        lead=np.take_along_axis(P,idx,-1)[...,0]
                        stats=[np.sum(x)/M.shape[1] for x in (win==n[good,None],win>=.7*n[good,None],lead==26)]
                        if not a.neg:stats.append(-1)
                        else:
                            neg=(rank[~good]/(n[~good,None]-1)).reshape(sum(~good),-1,a.batch).max(-1)
                            pos=(rank[good]/(n[good,None]-1)).reshape(M.shape).max(-1)
                            stats.append(((win>=.70*n[good,None])&(pos>=np.quantile(neg,.85))).sum()/M.shape[1])
                        scores.append([round(float(v),2) for v in stats])
                    print(now(),name,mode,temp,round(time.time()-t,2),sum(good),scores,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag');p.add_argument('models')
    p.add_argument('--temps',type=int,nargs='+',default=[92,108])
    p.add_argument('--modes',type=int,nargs='+',default=[0,6,3206,3078])
    p.add_argument('--n',type=int,default=50);p.add_argument('--reps',type=int,default=48)
    p.add_argument('--holes',type=int,nargs='*',default=[34,41,45,47])
    p.add_argument('--batch',type=int,default=8);p.add_argument('--steps',type=int,default=9800)
    p.add_argument('--threads',type=int,default=3);p.add_argument('--seed',type=int,default=444154)
    p.add_argument('--neg',type=int,default=1);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    compare(p.parse_args())
