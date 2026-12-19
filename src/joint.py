"""Known-key calibration of annealing with a proposed indicator start.
Use only the opening, derive the true encrypted indicator at the observed
clear display. Artificial holes are additional to the original holes.
The model assumes an operator start guess is CORRECT, so it does not
measure the chance of guessing that start or of an ungarbled header.
"""
from htrial import *
fn=C.CDLL(str(ROOT/'build/joint.dll')).joint
fn.argtypes=f.argtypes[:-2]+[C.c_int,C.c_int]+f.argtypes[-2:];fn.restype=None
def inputs(n,holes,randomize=False):
    for lab,x in json.loads((ROOT/'data/controls.json').read_text()).items():
        if len(x['ct'])<n:continue
        g=x['ind'].split()[0];p=x['plug'];key=x['st'];w=x['w'];ring=x['ring']
        e=crypt(w,ring,g,p,key)
        ct=x['ct'][:n]
        ct=''.join('-' if i+1 in holes else c for i,c in enumerate(ct))
        if ct.count('-')>len(holes)+4:continue
        packed=np.array([26 if c=='-' else ABC.index(c) for c in ct+e+key],'u1')
        b=np.array(board(p),'u1')
        ix=np.r_[rows(index(w,ring,key,n),n),rows(index(w,ring,g,3),3)]
        rr=scrambler(w)[ix].copy()
        assert len(rr)==n+3
        yield lab,packed,rr,b,x['ind'].split()[1]==e
def one(job,ng,q,a,seed,mode,bonus,period,temp):
    lab,c,r,b,match=job;steps=a.steps;reps=a.reps;n=a.n
    sc=np.empty(reps,'i4');bs=np.empty((reps,26),'u1')
    fn(*ptr(c,r),n,ng.ctypes.data,steps,reps,temp,.15,seed,mode|8192,bonus,period,*ptr(sc,bs))
    obs=c[:n+3];cc=np.minimum(obs,25)
    pp=bs[np.arange(reps)[:,None],r[np.arange(n+3),bs[:,cc]]];pp[:,obs==26]=26
    ref=b[r[np.arange(n+3),b[cc]]];ref[obs==26]=26
    assert (ref[n:]==c[n+3:]).all()
    hits=(pp[:,n:]==ref[n:]).sum(axis=1)
    pts=pp[:,:n].copy();qs=quad(pts,q)
    for i in {0,int(sc.argmax()),int(qs.argmax())}:
        text=strpt(pts[i])
        assert checkscore(text,ng)==sc[i]-hits[i]*bonus
        assert qgram.check(text,q)==qs[i]
    m=(pts==ref[:n]).sum(1)-sum(obs==26)
    return lab,n-sum(obs==26),hits,sc,qs,m,(bs==b).sum(1)
def runjoint(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    end=dt.datetime.fromisoformat(a.until).timestamp()
    table=qgram.table('q-.22-.36-.1-.24-.38-.38-25-.15')
    data=list(inputs(a.n,a.holes))
    print(now(),len(data),'controls',sum(x[-1] for x in data),'headers as recorded',a,flush=True)
    (d/'settings.json').write_text(json.dumps(vars(a),indent=2))
    ng=get(a.model)
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for encoded in a.proposals:
            mode,period,bonus=map(int,encoded.split(','))
            for temp in a.temps:
                if time.time()>=end or (d/'STOP').exists():return
                t=time.time()
                fname=d/f'm{mode}_p{period}_b{bonus}_t{temp}.npz'
                if fname.exists():continue
                fs=[pool.submit(one,job,ng,table,a,a.seed+i*11679,mode,bonus,period,temp) for i,job in enumerate(data)]
                lab,n,hits,sc,qs,m,b=map(np.asarray,zip(*(task.result() for task in fs)))
                np.savez(fname,lab=lab,n=n,hits=hits,sc=sc,quad=qs,matches=m,plugs=b)
                passed=(hits==3)
                shape=(len(lab),-1,a.batch)
                idx=(qs+10000*hits).reshape(shape).argmax(-1)[...,None]
                def top(z):return np.take_along_axis(z.reshape(shape),idx,-1)[:,:,0]
                def mean(f):return round(float(f.sum()/idx.shape[1]),3)
                rate=(b==26).mean()
                print(now(),encoded,temp,round(time.time()-t,2),len(lab),
                     'exact leads',mean(top(b)==26),'raw',mean((top(m)==n[:,None])&top(passed)),
                     'near',mean((top(m)>=n[:,None]*.7)&top(passed)),'any near',mean(m.reshape(shape).max(-1)>=.7*n[:,None]),
                     'any exact',mean(b.reshape(shape).max(-1)==26),'header rate',round(float(passed.mean()),4),
                     'single rate',round(float(rate),5),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('tag');p.add_argument('--model',default='n-.17-.36-.15-.17-.08-28-.3')
    p.add_argument('--proposals',nargs='+',default=['6,0,0','6,0,160','6,8,100','6,8,165','6,8,235','16390,8,230','65542,8,230','3206,8,170'])
    p.add_argument('--temps',type=int,nargs='+',default=[92,110]);p.add_argument('--n',type=int,default=50)
    p.add_argument('--holes',type=int,nargs='*',default=[34,41,45,47])
    p.add_argument('--reps',type=int,default=48);p.add_argument('--steps',type=int,default=10500);p.add_argument('--batch',type=int,default=8)
    p.add_argument('--threads',type=int,default=2);p.add_argument('--seed',type=int,default=630914)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    runjoint(p.parse_args())
