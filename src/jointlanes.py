"""Joint physical attack with all-restart crib screening, KLJBO.
Keep the search trajectory of jsearch.py exactly. Evaluate *each* terminal
board on the same physical settings for context-motivated guesses,
separately from the default, independent score per physical setting.
Retain both types in one array, identifying why each row was saved.
"""
from jsearch import *
import terms,rank,concurrent.futures as cf
def fullsrc(src):
    mark='    // Header-then-quad ordering.'
    assert src.count(mark)==1
    return src.split(mark)[0]+"""
    out+=32*get_global_id(0);
    *((global int*)out)=last*100000+rescore(pb,rot,gng+18252);
    for(int i=0;i<26;i++)out[i+4]=P(i);
    out[30]=(uchar)pairs;out[31]=0;
}
"""
class Bundle(JointEngine):
    def __init__(self,a,ng,qt,src,phys):
        super().__init__(a,ng,qt,fullsrc(src),phys)
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,(a.batch+a.nt//a.reps)*a.reps*32)
    def group(self,offset,size,steps,seed):
        a=self.a;unit=a.nt//a.reps;count=len(self.phys)
        assert 0<=offset and offset+size<=count and size<=a.batch
        padded=(size+unit-1)//unit*unit
        start=max(0,min(offset,count-padded));trim=offset-start
        res=np.empty((size,a.reps,32),'u1')
        self.kr(self.q,(padded*a.reps,),(a.nt,),self.base,self.paths,self.gng,self.buf,
            np.uint32(start),np.uint32(seed),np.int32(steps),np.float32(a.temp),np.float32(a.end))
        cl.enqueue_copy(self.q,res,self.buf,src_offset=trim*32*a.reps,is_blocking=True)
        return res
def choice(raw):
    n,m,_=raw.shape
    val=scores(raw.reshape((-1,32))).reshape((n,m))
    j=np.argmax(val,axis=1)
    return raw[np.arange(n),j].copy()
def keep_top(x,count):
    if len(x)<=count:return np.arange(len(x))
    return np.argpartition(-x,count-1)[:count]
def select(w,d,a,phys,ids,raw,terms_data,labels,spent,save=True):
    # The engine may start a new order in parallel. Arrays received by
    # this worker are private or read-only and do not use engine state.
    t=time.time();reps=a.reps;N=len(raw);n=len(a.ct)
    qual,dup=terms.calc(w,a.ct,ids,raw,terms_data,a.ref)
    q=qual.reshape((-1,len(labels)));copies=dup.ravel()
    b=raw.reshape((-1,32));s=scores(b).copy()
    best=np.argmax(s.reshape((N,reps)),axis=1)
    win=np.arange(N)*reps+best
    assert np.all(copies[win]>0)
    hist=np.bincount(s[win]//100000,minlength=4)
    eligible=(copies>0)&(s>=300000)
    nuniq=int(np.count_nonzero(copies));nfit=int(eligible.sum())
    why=np.zeros(len(s),'u2')
    picked=win[keep_top(s[win],a.keep)]
    why[picked]|=1
    # Scores only split ties in the contextual ordering. Soft scores use
    # 8 units of reward per agreement and subtract known positions once.
    assert len(labels)<13
    for k in range(len(labels)):
        val=q[:,k].astype('i4')*100000+s-300000
        val[~eligible]=-200000000
        jj=keep_top(val,min(a.pergroup,nfit)) if nfit else np.array([],dtype='i4')
        assert np.all(eligible[jj])
        why[jj]|=2<<k
    recurrent=eligible&(copies>=3)
    why[recurrent]|=16384
    # Protect better general language results from non-winning lanes.
    score=s.copy();score[~eligible]=-200000000
    if nfit:why[keep_top(score,min(nfit,a.keep+a.pergroup))]|=32768
    take=np.flatnonzero(why)
    ix=take[np.argsort(-s[take],kind='stable')]
    sub=ix//reps;pk=phys[sub];ii=ids[sub];p=b[ix,4:30].copy()
    x=dict(ids=ii,physical=pk,score=s[ix],boards=p,lane=(ix%reps).astype('u1'),
        copies=copies[ix],reason=why[ix],winner=(win[sub]==ix),context=q[ix],header_hist=hist,
        trial_count=np.int64(len(s)),unique_terminal=np.int64(nuniq),exact_terminal=np.int64(nfit),
        quantiles=np.percentile(s[win],[50,90,99,99.9,99.99,100]))
    assert np.count_nonzero(x['reason']&1)==min(N,a.keep)
    assert np.all((p>np.arange(26)).sum(1)==b[ix,30])
    # Independent full checks on one high contextual match per group.
    g,enc=a.ind.split()
    for j in set([0,len(ix)-1]+[int(np.argmax(x['context'][:,k])) for k in range(len(labels))]):
        start,ring=anchor.setting(pk[j],a.choices)
        plug=plugs(p[j]);header=external(w,ring,g,plug,enc,a.ref)
        assert sum(c==v for c,v in zip(start,header))==s[ix[j]]//100000
        assert index(w,ring,start,n)==ii[j]
        pt=plain(w,ii[j],plug,a.ct,a.ref)
        assert external(w,ring,start,plug,pt,a.ref)==a.ct
        assert qgram.check(pt,qt_global)==s[ix[j]]%100000
        bins,pen,ends=terms_data
        code=np.array([ABC.index(v) if v in ABC else 26 for v in pt])
        points=8*np.sum(bins[:,:n]==code,axis=1)-pen
        assert np.array_equal(x['context'][j],[y.max() for y in np.split(points,ends[:-1])])
    if save:
        if a.archive:
            import compact
            compact.save(d,w,raw)
        tmp=d/(w+'.tmp.npz');np.savez(tmp,**x);tmp.replace(d/(w+'.npz'))
    print(now(),w,N,len(ix),'terminals',len(s),'unique',nuniq,'header',nfit,
        'recurrent',int(recurrent.sum()),'max',int(s[ix[0]]),'context',x['context'].max(0).tolist(),
        'gpu',round(spent,2),'host',round(time.time()-t,2),plain(w,ii[0],plugs(p[0]),a.ct,a.ref),flush=True)
    return x
def main(a):
    global qt_global
    m=peer.lookup(a.target);a.ct=a.ct or m['ct'];a.ind=a.ind or m['ind'];a.paths='physical-all-lanes'
    a.choices=list(keyset(a.keys,a.ind))
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    if a.adjacent:orders=[w for w in orders if all(x!=y for x,y in zip(w,a.adjacent))]
    assert orders and all(w in ORDERS for w in orders)
    phys,nrings=enumerated(a)
    ng=choose_ng(a);qt_global=qt=qgram.table(a.quad)
    src=generation(a,len(phys));spec,masks=terms.masks(a.ct,a.forms);labels=list(spec)
    opts=dict(vars(a),nrings=nrings,grid=len(phys),ng_sha256=hashlib.sha256(ng.tobytes()).hexdigest(),
        qhash=hashlib.sha256(qt.tobytes()).hexdigest(),kernel=hashlib.sha256(fullsrc(src).encode()).hexdigest(),
        groups=labels,phrases=[len(spec[k]) for k in labels],form_hash=sha(ROOT/'data'/a.forms),
        src={k:sha(ROOT/'src'/k) for k in ['jointlanes.py','terms.c','terms.py','jsearch.py','joint.cl','guided.cl','anchor.py','paths.py']})
    if a.archive:opts['src'].update({k:sha(ROOT/'src'/k) for k in ['compact.c','compact.py']})
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    meta=d/'settings.json'
    if meta.exists():
        old=json.loads(meta.read_text())
        for k in opts:
            if k not in ['until','orders','src']:assert opts[k]==old[k],(k,opts[k],old[k])
    else:meta.write_text(json.dumps(opts,indent=2))
    print(now(),len(orders),'orders x',len(a.choices),'starts x',nrings,'rings x',a.reps,'restarts =',len(orders)*len(phys)*a.reps,labels,opts['phrases'],flush=True)
    b=Bundle(a,ng,qt,src,phys)
    if a.bench:
        orig=JointEngine(a,ng,qt,src,phys)
        ctrl=json.loads((ROOT/'data/controls.json').read_text()).get(a.target)
        w=ctrl['w'] if ctrl else orders[0];b.prepare(w);orig.prepare(w)
        target=len(phys)//2
        if ctrl:
            r,g,h=[-v%26 for v in num(ctrl['ring'])]
            j=a.choices.index(ctrl['st'])*17576+r*676+g*26+h
            target=int(np.flatnonzero(phys==j)[0])
        for i in range(a.trials+1):
            length=min(a.batch,len(phys))-(3 if not i else 0)
            off=max(0,min(target-length//2,len(phys)-length)) if i else len(phys)-length
            seed=a.seed+i*21223;steps=a.steps if i else 51
            ts=time.time();raw=b.group(off,length,steps,seed);spent=time.time()-ts
            old=orig.batch(off,length,steps,seed)
            assert np.array_equal(old[:,:30],choice(raw)[:,:30])
            for u in range(a.reps):b.validate(off,raw[:,u].copy())
            ids=b.project(np.arange(off,off+length))
            z=select(w,d,a,phys[off:off+length],ids,raw,masks,labels,spent,False)
            print('Original winners agree, all lanes independently sampled',length,'settings',flush=True)
            if ctrl and off<=target<off+length:
                want=np.array(board(ctrl['plug']),'u1')
                before=np.flatnonzero((raw[target-off,:,4:30]==want).all(1))
                after=np.flatnonzero((z['boards']==want).all(1)&(z['physical']==phys[target]))
                print('Control',a.target,'true board lanes',before,'retained positions',after,flush=True)
        return
    until=dt.datetime.fromisoformat(a.until).timestamp();started=time.time()
    pending=None
    with cf.ThreadPoolExecutor(1) as pool:
        for w in orders:
            if (d/(w+'.npz')).exists():continue
            t=time.time();b.prepare(w);raw=np.empty((len(phys),a.reps,32),'u1')
            for off in range(0,len(phys),a.batch):
                if time.time()>=until or (d/'STOP').exists():
                    print(now(),'paused',w,off,flush=True)
                    if pending:pending.result()
                    return
                n=min(a.batch,len(phys)-off)
                row=b.group(off,n,a.steps,a.seed+ORDERS.index(w)*12345)
                if off==0:
                    b.validate(off,choice(row));b.validate(off,row[:,0].copy())
                raw[off:off+n]=row
            ix=b.project(np.arange(len(raw)))
            if pending:pending.result()
            pending=pool.submit(select,w,d,a,phys,ix,raw,masks,labels,time.time()-t)
        if pending:pending.result()
    print(now(),'done',round(time.time()-started,3),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(add_help=False);p.add_argument('--forms',default='k-late-matches.txt')
    p.add_argument('--archive',action='store_true')
    p.add_argument('--pergroup',type=int,default=2200);o,sys.argv[1:]=p.parse_known_args()
    a=parse();a.forms=o.forms;a.pergroup=o.pergroup;a.archive=o.archive
    main(a)

