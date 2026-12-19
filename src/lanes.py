"""Keep every indicator-compatible restart AND a separate language tail.

The GPU uses guided.py's annealer unchanged. Rather than choosing just
one terminal board in each group, copy all of them back. For each distinct
terminal board use a CPU ring-mask test from the two rightmost indicator
equations; test the first equation at each surviving left ring. Also retain
the top language winner at each of --keep paths irrespective of indicator,
and any board reached identically by at least three restarts at one path.

An order may contain several *different* boards at a normalized path. It
can be the focus of a consensus comparison but not the reference.
"""
import argparse,sys,hashlib,time,datetime as dt,concurrent.futures as cf
from search import *
import guided,neighbor,qgram,rank
import ctypes as C
from peer import lookup
api=C.CDLL(str(ROOT/'build/lanes.dll')).lanefit
api.argtypes=[C.c_int]*3+[C.c_void_p]*7;api.restype=None
def passing(args,first,raw):
    assert raw.dtype==np.uint8 and raw.flags.c_contiguous and raw.ndim==3 and raw.shape[2]==32
    n,reps,_=raw.shape
    res=np.empty((n,reps,2),'i4')
    api(first,n,reps,*rank.ptr(raw,*args,res))
    assert np.all(res[:,:,1].sum(1)==reps)
    return res
def masktest():
    rng=np.random.default_rng(641163);total=fits=0
    for refl in ['B','C']:
        for name in ['LXACA','EHSTQ','JBIYH','KLJBO','RXPSB','BYQMZ']:
            m=lookup(name);n=len(m['ct']);ind=m['ind'];w=rng.choice(ORDERS)
            inv=neighbor.Neighbor(w,refl,n,ind)
            for h in [0,1,len(schedules(n)[0])//2,len(schedules(n)[0])-1]:
                first=h*17576+int(rng.integers(0,16999))
                raw=np.zeros((90,8,32),'u1')
                bs=np.tile(np.arange(26,dtype='u1'),(720,1));sh=rng.permuted(bs,axis=1)
                for j in range(0,20,2):
                    bs[np.arange(720),sh[:,j]]=sh[:,j+1]
                    bs[np.arange(720),sh[:,j+1]]=sh[:,j]
                raw.reshape((-1,32))[:,4:30]=bs
                raw[:,3]=raw[:,0];raw[:,5]=raw[:,1];raw[:,7]=raw[:,1]
                got=passing(inv.args,first,raw)
                assert np.all(got[:,:,1]==[2,3,1,0,1,0,1,0])
                x=np.arange(first,first+len(raw),dtype='i4').repeat(8)
                ref=rank.testind(w,n,x,bs,ind,refl)[:,0].reshape((-1,8))
                assert np.all(got[:,:,0]==(got[:,:,1]>0)*ref)
                fits+=int(got[:,:,0].sum());total+=len(x)
    print(total,'random board entries with forced duplicates, both reflectors,',fits,'indicator matches, all counts agree')
def emit(src):
    # Each work-item now writes only its own board; no shared reduction.
    needle='    // Retain the best restart for each rotor path.'
    assert src.count(needle)==1
    return src.split(needle)[0]+"""
    out+=32*get_global_id(0);
    *((global int*)out)=rescore(pb,rot,gng+18252);
    for(int i=0;i<26;i++)out[i+4]=P(i);
    out[30]=(uchar)pairs;out[31]=0;
}
"""
class Lanes(Engine):
    def __init__(self,ct,a,ng,qt,src):
        dev=next(d for p in cl.get_platforms() for d in p.get_devices() if d.type & cl.device_type.GPU)
        self.ctx=cl.Context([dev]);self.q=cl.CommandQueue(self.ctx)
        self.a=a;self.ct=ct;self.n=n=len(ct);self.ng=ng;self.qt=qt
        self.table=schedules(n)[0];assert a.nt%a.reps==0
        assert a.nt//a.reps*n*26+28*a.nt+18252*a.tl<=dev.local_mem_size
        opts=f'-DNT={a.nt} -DREPS={a.reps} -DLEN={n} -DTL={a.tl} -DTABLE='+('local' if a.tl else 'global')
        self.prog=cl.Program(self.ctx,src).build(options=opts);self.kr=self.prog.sa
        print(now(),dev.name,opts,self.kr.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE,dev),flush=True)
        self.gng=self.ro(np.r_[ng,qt]);self.paths=self.ro(self.table)
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,(a.batch+a.nt//a.reps)*a.reps*32);self.w=None
    def batch(self,w,first,count,seed,steps=0):
        a=self.a;unit=a.nt//a.reps
        if self.w!=w:self.base=self.ro(scrambler(w,a.ref));self.w=w
        assert count<=a.batch and first+count<=len(self.table)*17576
        padded=(count+unit-1)//unit*unit
        start=max(0,min(first,len(self.table)*17576-padded))
        trim=first-start
        self.kr(self.q,(padded*a.reps,),(a.nt,),self.base,self.paths,self.gng,self.buf,
            np.uint32(start),np.uint32(seed),np.int32(steps or a.steps),np.float32(a.temp),np.float32(a.end))
        raw=np.empty((count,a.reps,32),'u1')
        cl.enqueue_copy(self.q,raw,self.buf,src_offset=trim*32*a.reps,is_blocking=True)
        return raw

def reduce(w,first,raw,cfg,inv,qt,validate=False,deep=False):
    t=time.time();a=cfg;ct=a.ct;n=len(ct)
    fit=passing(inv.args,first,raw)
    rows=raw.reshape((-1,32));vals=scores(rows)
    best=np.argmax(vals.reshape((-1,a.reps)),axis=1)
    pick=np.arange(len(raw))*a.reps+best
    m,o=fit.reshape((-1,2)).T
    assert np.all(o[pick]>0)
    take=np.flatnonzero((m>0)|(o>=3))
    if validate or deep:
        subset=np.arange(len(rows)) if deep else np.unique(np.r_[pick[:250],take[:100],len(rows)-1])
        bs=rows[subset,4:30].copy()
        assert np.all(bs[np.arange(len(subset))[:,None],bs]==np.arange(26))
        assert np.all((bs>np.arange(26)).sum(1)==rows[subset,30]) and rows[subset,30].max()<=10
        ids=(first+subset//a.reps).astype('i4')
        chk=rank.testind(w,n,ids,bs,a.ind,a.ref)
        assert np.array_equal(chk[:,0]*(o[subset]>0),m[subset])
        for k in np.unique(np.r_[np.argmax(vals),pick[:4],take[:4],len(rows)-1]):
            p=plugs(rows[k,4:30]);ix=first+k//a.reps
            pt=plain(w,ix,p,ct,a.ref)
            assert qgram.check(pt,qt)==vals[k]
            if m[k]:
                hits=recover(w,ix,p,n,a.ind,a.ref);assert len(hits)==m[k]
                ring,st,_=hits[0]
                assert external(w,ring,a.ind[:3],p,a.ind[4:],a.ref)==st
                assert external(w,ring,st,p,pt,a.ref)==ct
    keep=np.union1d(pick,take)
    ids=(first+keep//a.reps).astype('i4');cnt=len(keep)
    return dict(ids=ids,boards=rows[keep,4:30].copy(),score=vals[keep].copy(),
        copies=o[keep].astype('u1'),fits=m[keep].astype('i4'),lane=(keep%a.reps).astype('u1'),
        winner=(keep%a.reps)==best[keep//a.reps]),(int((o>0).sum()),int((m>0).sum()),int(m.sum()),time.time()-t)
def writeout(d,w,stats,parts,a,elapsed):
    v={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    order=np.argsort(-v['score'],kind='stable')
    winners=order[v['winner'][order]];assert len(np.unique(v['ids'][winners]))==len(winners)
    good=(v['fits']>0)|(v['copies']>=3)
    good[winners[:a.keep]]=True
    ix=order[good[order]]
    z={k:x[ix] for k,x in v.items()}
    cum=np.sum(stats,axis=0);assert np.count_nonzero(z['fits'])==cum[1]
    assert int(z['fits'].sum())==cum[2]
    tmp=d/(w+'.tmp.npz')
    np.savez(tmp,**z,quantiles=np.percentile(v['score'][winners],[50,90,99,99.9,99.99,100]),
        unique_terminal=np.int64(cum[0]),visited=np.int64(len(winners)),lane_count=np.int64(a.reps*len(winners)))
    tmp.replace(d/(w+'.npz'))
    p=plugs(z['boards'][0]);best=plain(w,int(z['ids'][0]),p,a.ct,a.ref)
    print(now(),w,len(winners),len(ix),'fits',int(cum[1]),'aliases',int(cum[2]),'repeats',int(np.sum(z['copies']>=3)),
          'top',z['score'][0],round(elapsed,2),'s, CPU',round(cum[3],2),best,flush=True)
def run(a):
    m=lookup(a.target);a.ct=a.ct or m['ct'];a.ind=m['ind'];n=len(a.ct)
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    qt=qgram.table(a.quad);ng=choose_ng(a)
    guided.options=a;guided.qtable=qt
    src=emit(guided.build_source(a.ct))
    cfg=dict(vars(a),selection='all exact indicator fits, all 3+ identical occurrences, plus keep best-per-path',
        qhash=hashlib.sha256(qt.tobytes()).hexdigest(),ng_sha256=hashlib.sha256(ng.tobytes()).hexdigest(),
        kernel=hashlib.sha256(src.encode()).hexdigest(),
        src={k:sha(ROOT/'src'/k) for k in ['lanes.py','lanes.c','guided.py','guided.cl','sa.cl','neighbor.c','neighbor.py','paths.py']})
    meta=d/'settings.json'
    if meta.exists():
        old=json.loads(meta.read_text())
        for k in cfg:
            if k not in ['until','orders','src']:assert cfg[k]==old[k],(k,cfg[k],old[k])
    else:meta.write_text(json.dumps(cfg,indent=2))
    print(now(),a,flush=True);start=time.time()
    e=Lanes(a.ct,a,ng,qt,src)
    no=int(sum(e.table[:,-1]<16));total=len(e.table)
    lo,hi={'no':(0,no),'slow':(no,total),'all':(0,total)}.get(a.paths,(0,None))
    if hi is None:lo,hi=map(int,a.paths.split(':'))
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    if a.bench:
        ctl=json.loads((ROOT/'data/controls.json').read_text()).get(a.target)
        w=ctl['w'] if ctl else orders[0];inv=neighbor.Neighbor(w,a.ref,n,a.ind)
        idx=index(w,ctl['ring'],ctl['st'],n) if ctl else lo*17576
        first=max(0,idx-a.batch//2)
        other=guided.Guided(a.ct,a,ng)
        for count,steps in [(a.batch-3,61),(a.batch,a.steps)]:
            bgn=time.time();raw=e.batch(w,first,count,a.seed,steps);elapsed=time.time()-bgn
            p,record=reduce(w,first,raw,a,inv,qt,True,True)
            prior=other.run(w,first,count,a.seed,steps)
            loc=np.flatnonzero(p['winner'])
            # Global work item, seed and board evolution must agree, except for
            # possible floating-point differences between compiler versions.
            agree=(prior[:,4:30]==p['boards'][loc]).all(1)
            print('All-lane cross-check',count,steps,round(elapsed,4),'seconds;',int(agree.sum()),'same winners;',record,flush=True)
            assert agree.all()
            if ctl and idx-first<count:
                true=np.all(raw[idx-first,:,4:30]==np.array(board(ctl['plug'])),axis=1)
                print('True board restarts',np.flatnonzero(true),'retained at',np.flatnonzero((p['ids']==idx)&np.all(p['boards']==board(ctl['plug']),axis=1)))
        return
    end=dt.datetime.fromisoformat(a.until).timestamp()
    with cf.ThreadPoolExecutor(1) as pool:
        for w in orders:
            if (d/(w+'.npz')).exists():continue
            inv=neighbor.Neighbor(w,a.ref,n,a.ind);jobs=[];t=time.time()
            for off in range(lo*17576,hi*17576,a.batch):
                if time.time()>=end or (d/'STOP').exists():
                    for f in jobs:f.cancel()
                    print(now(),'stopped at partial order',w,off,flush=True);return
                count=min(a.batch,hi*17576-off)
                raw=e.batch(w,off,count,a.seed+ORDERS.index(w)*12345)
                jobs.append(pool.submit(reduce,w,off,raw,a,inv,qt,off==lo*17576))
                if len(jobs)>4:jobs[-5].result()
            parts,stats=zip(*(f.result() for f in jobs))
            writeout(d,w,stats,parts,a,time.time()-t)
    print(now(),'done',round(time.time()-start,2),flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':masktest();sys.exit()
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--guide',type=int,default=3206)
    p.add_argument('--quad',default='q-.22-.36-.1-.24-.38-.38-25-.15')
    options,sys.argv[1:]=p.parse_known_args()
    a=arguments();a.guide=options.guide;a.quad=options.quad
    run(a)
