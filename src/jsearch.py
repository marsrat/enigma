"""Search the indicator and the body as a joint problem on the GPU.
The physical tuples (order, ring, proposed start) are enumerated exactly
within the specified subset. Plugboard optimization is stochastic.
For every restart, the indicator is a three-letter crib on a second
display with the same day key, irrespective of where turnovers occur.
"""
import anchor,qgram,qsearch,peer
from search import *
def keyset(name,ind):
    core=tuple(dict.fromkeys(anchor.proposed('keyboard',ind)+anchor.proposed('observed',ind)))
    if name=='all':return tuple(''.join(x) for x in product(*[ABC.replace(c,'') for c in ind.split()[1]]))
    # Additional keys reported by Sullivan & Weierud, Figs. 7 and 9,
    # plus their discussion of repeated trigrams, not observations
    # of the actual target operators. Separate mentions from controls.
    others=anchor.proposed('BEN,ALP,WAS,RAS,JRP,GRA,WER,QWE,BEY,SIE,KRU,DIE,EID,GBT,GLA,DAN,SIL,ROT,FUT,GUT',ind)
    if name=='historic':return tuple(x for x in others if x not in core)
    if name=='regular':return tuple(dict.fromkeys(core+others))
    if name=='core':return core
    if name=='extra':return tuple(x for x in anchor.proposed('weak',ind) if x not in core)
    if name=='union':return tuple(dict.fromkeys(core+anchor.proposed('weak',ind)))
    return anchor.proposed(name,ind)
def generation(a,count):
    ct=a.ct;mode=a.guide
    extent=(12 if mode&1024 else 8) if mode&128 else 5
    pos=[j+2 for j in range(len(ct)-extent+1) if '-' not in ct[j:j+extent]]
    assert pos and len(ct)<=255 and a.period>0 and a.bonus>=0
    frag=(ROOT/'src/guided.cl').read_text()
    frag=frag.replace('// CIPHERTEXT',','.join(str(max(0,ABC.find(c))) for c in ct))
    frag=frag.replace('// POSITIONS',','.join(map(str,pos))).replace('// QUAD',qsearch.code(ct))
    src=(ROOT/'src/joint.cl').read_text().replace('// GUIDANCE',frag).replace('// BODY',code(ct))
    head=''.join(f'#define E{k} {v}\n' for k,v in enumerate(num(a.ind.split()[1])))
    return head+f'#define GM {mode}\n#define NS {len(pos)}\n#define BONUS {a.bonus}\n#define PERIOD {a.period}\n#define TOTAL {count}\n'+src
def enumerated(a):
    valid=anchor.rings(a.banned,a.unique)
    neg=np.array([i*26+j for i,r in enumerate(valid) for j in range(26) if (int(r)>>j)&1],dtype='i4')
    if a.rings or a.radius>=0:
        g=np.array(num(a.ind.split()[0]))
        wanted=[]
        if a.rings:
            for x in a.rings.split(','):
                if x in ['same','plus','minus']:
                    shift={'same':0,'plus':-1,'minus':1}[x]
                    x=letters(g+shift)
                assert len(x)==3;wanted.append(num(x))
        if a.radius>=0:
            for shift in product(range(-a.radius,a.radius+1),repeat=3):
                if sum(abs(t) for t in shift)>=a.minrad:wanted.append((g+shift)%26)
        valid_restriction=(-np.array(wanted,'i4')%26)@np.array([676,26,1],'i4')
        neg=np.intersect1d(neg,valid_restriction)
    assert len(neg) and len(a.choices)
    if len(neg)*len(a.choices)>5000000:raise ValueError('Split by rings or keys')
    physical=(np.arange(len(a.choices),dtype='i4')[:,None]*17576+neg).ravel().copy()
    return physical,len(neg)
class JointEngine(Engine):
    def __init__(self,a,ng,qt,src,phys):
        device=next(d for p in cl.get_platforms() for d in p.get_devices() if d.type & cl.device_type.GPU)
        self.ctx=cl.Context([device]);self.q=cl.CommandQueue(self.ctx)
        self.a=a;self.ct=a.ct;self.n=n=len(a.ct);self.ng=ng;self.qt=qt;self.phys=phys
        assert a.nt%a.reps==0 and a.batch>=a.nt//a.reps and len(phys)>=a.nt//a.reps
        expect=a.nt//a.reps*(n+3)*26+32*a.nt+18252*a.tl
        if expect>device.local_mem_size:raise ValueError(('shared',expect,device.local_mem_size))
        opts=f'-DNT={a.nt} -DREPS={a.reps} -DLEN={n} -DTL={a.tl} -DTABLE='+('local' if a.tl else 'global')
        self.prog=cl.Program(self.ctx,src).build(options=opts)
        self.kr=self.prog.sa
        print(now(),device.name,'shared',self.kr.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE,device),
            'private',self.kr.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE,device),opts,flush=True)
        self.gng=self.ro(np.r_[ng,qt])
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,(a.batch+a.nt//a.reps)*32)
        self.w=None
    def prepare(self,w):
        self.base=self.ro(scrambler(w,self.a.ref));self.w=w
        choices=tuple(self.a.choices)
        g=self.a.ind.split()[0]
        starts=np.array([num(k) for k in choices],'u1')
        if len(choices)<1000:
            disp,self.freeze=anchor.windows(w,self.n,g,choices)
        else:
            code=starts.astype('i4')@np.array([676,26,1],'i4')
            self.freeze=peer.project(w,self.n,0,code)
            disp=np.empty((len(starts),self.n+3,3),'u1')
            disp[:,:3,:]=np.array(list(path(w,'AAA',g,3)))
            pos=starts.copy()
            for j in range(self.n):
                carry=pos[:,1]==NOTCH[w[1]]
                pos[:,1]+=carry|(pos[:,2]==NOTCH[w[2]])
                pos[:,0]+=carry;pos[:,2]+=1;pos%=26
                disp[:,3+j,:]=pos
        rows=np.concatenate((disp[:,3:,:],disp[:,:3,:],starts[:,None,:]),axis=1)
        self.paths=self.ro(np.r_[self.phys.view('u1'),rows.ravel()])
    def batch(self,offset,size,steps,seed):
        a=self.a;unit=a.nt//a.reps;count=len(self.phys)
        assert 0<=offset and offset+size<=count and size<=a.batch
        padded=(size+unit-1)//unit*unit
        start=max(0,min(offset,count-padded));trim=offset-start
        res=np.empty((size,32),'u1')
        self.kr(self.q,(padded*a.reps,),(a.nt,),self.base,self.paths,self.gng,self.buf,
            np.uint32(start),np.uint32(seed),np.int32(steps),np.float32(a.temp),np.float32(a.end))
        cl.enqueue_copy(self.q,res,self.buf,src_offset=trim*32,is_blocking=True)
        return res
    def project(self,wh):return anchor.project({'id':self.phys[wh]},self.freeze)
    def validate(self,off,res):
        a=self.a;w=self.w;sc=scores(res);g,enc=a.ind.split()
        wh=np.r_[np.argmax(sc),np.arange(0,len(sc),max(1,len(sc)//11)),len(sc)-1]
        ids=self.project(off+wh)
        for j,i in enumerate(wh):
            b=res[i,4:30]
            assert np.all(b[b]==np.arange(26)) and np.sum(b>np.arange(26))<=10
            p=plugs(b)
            st,ring=anchor.setting(self.phys[off+i],a.choices)
            assert index(w,ring,st,len(a.ct))==ids[j]
            pt=crypt(w,ring,st,p,a.ct,a.ref)
            assert plain(w,int(ids[j]),p,a.ct,a.ref)==pt
            answer=crypt(w,ring,g,p,enc,a.ref)
            hits=sum(x==y for x,y in zip(answer,st))
            expected=100000*hits+qgram.check(pt,self.qt)
            assert int(sc[i])==expected,(off,i,pt,st,answer,sc[i],expected,b)
            if j==0:
                assert external(w,ring,g,p,enc,a.ref)==answer
                assert external(w,ring,st,p,pt,a.ref)==a.ct
def run(a):
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    m=peer.lookup(a.target)
    a.ct=a.ct or m['ct'];a.ind=a.ind or m['ind'];a.paths='physical'
    a.choices=list(keyset(a.keys,a.ind))
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    if a.adjacent:orders=[w for w in orders if all(x!=y for x,y in zip(w,a.adjacent))]
    assert orders and all(w in ORDERS for w in orders)
    phys,nrings=enumerated(a)
    ng=choose_ng(a);qt=qgram.table(a.quad)
    src=generation(a,len(phys))
    opts=dict(vars(a),nrings=nrings,grid=len(phys),ng_sha256=hashlib.sha256(ng.tobytes()).hexdigest(),
        qhash=hashlib.sha256(qt.tobytes()).hexdigest(),kernel=hashlib.sha256(src.encode()).hexdigest(),
        src={k:sha(ROOT/'src'/k) for k in ['search.py','jsearch.py','joint.cl','guided.cl','anchor.py','paths.py']})
    meta=d/'settings.json'
    if meta.exists() and not a.bench:
        old=json.loads(meta.read_text())
        for k in opts:
            if k not in ['until','pause','orders','src']:assert opts[k]==old[k],(k,opts[k],old[k])
    else:meta.write_text(json.dumps(opts,indent=2))
    print(now(),{k:v for k,v in vars(a).items() if k!='choices'},flush=True)
    print('grid',len(orders),'orders x',len(a.choices),'starts x',nrings,'rings =',len(phys)*len(orders),flush=True)
    start_time=time.time()
    e=JointEngine(a,ng,qt,src,phys)
    if a.bench:
        control=json.loads((ROOT/'data/controls.json').read_text()).get(a.target,{})
        w=control.get('w',orders[0]);e.prepare(w);target=0
        if control and control['st'] in a.choices:
            x,y,z=[-v%26 for v in num(control['ring'])]
            id=a.choices.index(control['st'])*17576+676*x+26*y+z
            pos=np.where(phys==id)[0]
            if pos.size:target=int(pos[0])
        count=min(a.batch,len(phys));off=max(0,min(target-count//2,len(phys)-count))
        e.validate(off,e.batch(off,count,44,a.seed))
        e.validate(len(phys)-count,e.batch(len(phys)-count,count,78,a.seed+121))
        for j in range(a.trials):
            t=time.time();res=e.batch(off,count,a.steps,a.seed+23949*j);elapsed=time.time()-t
            e.validate(off,res)
            sc=scores(res);i=target-off;st,ring=anchor.setting(phys[target],a.choices)
            p=plugs(res[i,4:30]);pt=crypt(w,ring,st,p,a.ct,a.ref)
            print(f'{elapsed:.4f}s, {count*a.reps*a.steps*e.n/1e9/elapsed:.2f} Gchar/s, {len(phys)*len(orders)/count*elapsed:.1f}s sweep, exact header {np.sum(sc>=300000)}, max {max(sc)} target {sc[i]}',w,ring,st,p,pt,control.get('pt','')[:e.n]==pt,flush=True)
        return
    until=dt.datetime.fromisoformat(a.until).timestamp()
    for w in orders:
        if (d/(w+'.npz')).exists():continue
        t=time.time();e.prepare(w);parts=[]
        for off in range(0,len(phys),a.batch):
            if time.time()>until or (d/'STOP').exists():
                print(now(),'stop request or deadline',w,off,flush=True);return
            n=min(a.batch,len(phys)-off)
            res=e.batch(off,n,a.steps,a.seed+ORDERS.index(w)*12345)
            if off==0:e.validate(off,res)
            parts.append(res)
            if a.pause:time.sleep(a.pause)
        res=np.concatenate(parts);sc=scores(res)
        e.validate(0,res)
        i=np.argsort(-sc,kind='stable')[:a.keep]
        ids=e.project(i);hist=np.bincount(sc//100000,minlength=4)
        tmp=d/(w+'.tmp.npz')
        np.savez(tmp,ids=ids,physical=phys[i],score=sc[i],boards=res[i,4:30],header_hist=hist,quantiles=np.percentile(sc,[50,90,99,99.9,99.99,100]))
        tmp.replace(d/(w+'.npz'))
        st,ring=anchor.setting(phys[i[0]],a.choices)
        pt=plain(w,int(ids[0]),plugs(res[i[0],4:30]),a.ct,a.ref)
        print(now(),w,len(res),f'{time.time()-t:.2f}s',f'heads={hist[3]}',f'max={sc[i[0]]}',f'floor={sc[i[-1]]}',ring,st,pt,flush=True)
    print(now(),'done',time.time()-start_time,flush=True)
def parse():
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--keys',default='core');p.add_argument('--ind')
    p.add_argument('--banned',default='');p.add_argument('--unique',action='store_true')
    p.add_argument('--adjacent');p.add_argument('--trials',type=int,default=2)
    p.add_argument('--rings',help='comma-separated ring settings or same,plus,minus (ground minus 0,1,-1)')
    p.add_argument('--radius',type=int,default=-1,help='maximum per-wheel distance from clear indicator')
    p.add_argument('--minrad',type=int,default=0,help='minimum sum of absolute distances within radius')
    p.add_argument('--bonus',type=int,default=219);p.add_argument('--period',type=int,default=8)
    p.add_argument('--guide',type=int,default=6)
    p.add_argument('--quad',default='q-.22-.36-.1-.24-.38-.38-25-.15')
    extra,sys.argv[1:]=p.parse_known_args();a=arguments()
    for k,v in vars(extra).items():setattr(a,k,v)
    if not a.model:a.model='n-.17-.36-.15-.17-.08-28-.3'
    return a
if __name__=='__main__':run(parse())
