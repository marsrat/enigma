"""GPU annealing search over all effective cores and turnover paths.
Default runtime guard is the first session's UTC cutoff. See --until.
"""
import argparse,datetime as dt,hashlib,json,os,time,sys
from paths import *
import pyopencl as cl
def now():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def loadng(wu=8,wb=8):
    def table(name,n):
        a=np.zeros((26,)*n,dtype=np.int32)
        for ln in (ROOT/'sources/jbiyh/data'/(name+'_1941_ln.txt')).read_text().splitlines():
            if ln.strip():
                s,v=ln.split()
                a[tuple(num(s))]=int(v)
        return a
    uni=table('Uni',1);bi=table('Bi',2);tri=table('Tri',3)
    c3=tri+(wb*bi[None,:,:]+wu*uni[None,None,:])//16
    c2=(wb*bi+wu*(uni[None,:]+uni[:,None]))//16
    return np.minimum(255,(np.r_[c3.ravel(),c2.ravel()]+4)//8).astype('u1')
def choose_ng(a):
    name=getattr(a,'model',None)
    if not name:return loadng(a.wu,a.wb)
    fn=ROOT/'data/models'/(name+'.npy')
    if not fn.exists():
        from gram import publish
        publish([name])
    z=np.load(fn)
    assert z.shape==(18252,) and z.dtype==np.uint8
    return z
def checkscore(pt,ng):
    s=0
    for st in pt.split('-'):
        xs=num(st)
        if len(xs)>1:s+=int(ng[17576+26*xs[0]+xs[1]])
        for a,b,c in zip(xs,xs[1:],xs[2:]):s+=int(ng[676*a+26*b+c])
    return s
def code(ct):
    lines=[]
    k=0
    for i,cc in enumerate(ct):
        if cc=='-':k=0;continue
        x,y,z='abc'[k%3],'abc'[(k+1)%3],'abc'[(k+2)%3]
        lines.append(f'{x}=P(rot[{26*i}+P({ABC.index(cc)})]);')
        if k==1:lines.append('s+=ng[17576+26*a+b];')
        if k>=2:lines.append(f's+=ng[{y}*676+{z}*26+{x}];')
        k+=1
    return '\n    '.join(lines)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
class Engine:
    def __init__(self,ct,a,ng):
        device=next(d for p in cl.get_platforms() for d in p.get_devices() if d.type & cl.device_type.GPU)
        self.ctx=cl.Context([device]);self.q=cl.CommandQueue(self.ctx)
        self.a=a;self.ct=ct;self.n=n=len(ct);self.ng=ng
        self.table=table=schedules(n)[0]
        assert a.nt%a.reps==0
        expect=a.nt//a.reps*n*26+32*a.nt+18252*a.tl
        if expect>device.local_mem_size:raise ValueError(('shared',expect,device.local_mem_size))
        src=(ROOT/'src/sa.cl').read_text().replace('// SCORE',code(ct))
        opts=f'-DNT={a.nt} -DREPS={a.reps} -DLEN={n} -DTL={a.tl} -DTABLE='+('local' if a.tl else 'global')
        self.prog=cl.Program(self.ctx,src).build(options=opts)
        self.kr=self.prog.sa
        print(now(),device.name,'shared',self.kr.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE,device),
            'private',self.kr.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE,device),opts,flush=True)
        self.gng=self.ro(ng);self.paths=self.ro(table)
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,a.batch*32)
        self.w=None
    def ro(self,arr):return cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=np.ascontiguousarray(arr))
    def run(self,w,first,count,seed,steps=None):
        a=self.a
        if self.w!=w:
            self.base=self.ro(scrambler(w,a.ref));self.w=w
        assert first+count<=len(self.table)*17576
        res=np.empty((count,32),'u1')
        for offset in range(0,count,a.batch):
            size=min(count-offset,a.batch);unit=a.nt//a.reps
            padded=(size+unit-1)//unit*unit
            start=max(0,min(first+offset,len(self.table)*17576-padded))
            trim=first+offset-start
            self.kr(self.q,(padded*a.reps,),(a.nt,),self.base,self.paths,self.gng,self.buf,
               np.uint32(start),np.uint32(seed),np.int32(steps or a.steps),np.float32(a.temp),np.float32(a.end))
            cl.enqueue_copy(self.q,res[offset:offset+size],self.buf,src_offset=trim*32,is_blocking=True)
        return res
def scores(x):return x[:,:4].view('<i4').ravel()
def validate(engine,w,first,res,verbose=False):
    sc=scores(res)
    idx=np.r_[np.argmax(sc),np.arange(0,len(sc),max(1,len(sc)//12))]
    for i in idx:
        b=res[i,4:30]
        assert np.all(b[b]==np.arange(26)) and np.sum(b>np.arange(26))<=10
        p=plugs(b)
        pt=plain(w,first+i,p,engine.ct,engine.a.ref)
        assert checkscore(pt,engine.ng)==sc[i],(pt,checkscore(pt,engine.ng),sc[i],b)
        if verbose: print(i,sc[i],pt,p)
def arguments():
    p=argparse.ArgumentParser()
    p.add_argument('target');p.add_argument('tag');p.add_argument('--orders',default='ALL')
    p.add_argument('--ref',default='B');p.add_argument('--ct');p.add_argument('--paths',default='no')
    p.add_argument('--bench',action='store_true');p.add_argument('--steps',type=int,default=2000)
    p.add_argument('--batch',type=int,default=16384);p.add_argument('--nt',type=int,default=128)
    p.add_argument('--reps',type=int,default=8);p.add_argument('--tl',type=int,default=1)
    p.add_argument('--temp',type=float,default=72);p.add_argument('--end',type=float,default=0.15)
    p.add_argument('--seed',type=int,default=120304);p.add_argument('--keep',type=int,default=10000)
    p.add_argument('--wu',type=int,default=8);p.add_argument('--wb',type=int,default=8);p.add_argument('--model')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    p.add_argument('--pause',type=float,default=0)
    return p.parse_args()
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    ct=a.ct or messages()[a.target]['ct'];n=len(ct);ng=choose_ng(a)
    opts=dict(vars(a),ct=ct,src={k:sha(ROOT/'src'/k) for k in ['search.py','paths.py','sa.cl']})
    if a.model:opts['ng_sha256']=hashlib.sha256(ng.tobytes()).hexdigest()
    else:opts.pop('model',None)
    meta=d/'settings.json'
    if meta.exists() and not a.bench:
        old=json.loads(meta.read_text())
        for k in opts:
            if k not in ['until','pause','orders','src']:assert opts[k]==old[k],(k,opts[k],old[k])
    else:meta.write_text(json.dumps(opts,indent=2))
    print(now(),a,ct,flush=True)
    start_time=time.time()
    e=Engine(ct,a,ng)
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    no=int(sum(e.table[:,-1]<16));total=len(e.table)
    lo,hi={'no':(0,no),'slow':(no,total),'all':(0,total)}.get(a.paths,(0,None))
    if hi is None:lo,hi=map(int,a.paths.split(':'))
    if a.bench:
        w=orders[0]
        if a.target=='JBIYH':w='541';id=index(w,'EXT','TZU',n)
        else:id=lo*17576
        first=max(0,id-a.batch//2)
        res=e.run(w,first,a.batch,a.seed,steps=40)
        validate(e,w,first,res)
        t=time.time()
        res=e.run(w,first,a.batch,a.seed)
        elapsed=time.time()-t
        validate(e,w,first,res)
        sc=scores(res);i=id-first
        print(f'{elapsed:.4f}s batch, {a.batch*a.reps*a.steps*n/1e9/elapsed:.2f} Gchar/s, {(hi-lo)*17576*60/a.batch*elapsed:.1f}s sweep, max {max(sc)} at {np.argmax(sc)+first}, target {sc[i]} at {id}')
        print(plain(w,id,plugs(res[i,4:30]),ct,a.ref),plugs(res[i,4:30]))
        print('Quantiles',np.percentile(sc,[50,99,99.9,99.99,100]))
        return
    until=dt.datetime.fromisoformat(a.until).timestamp()
    # Files are atomic, one order and range per file.
    for w in orders:
        if (d/(w+'.npz')).exists():continue
        t=time.time();parts=[]
        for offset in range(lo*17576,hi*17576,a.batch):
            if time.time()>until or (d/'STOP').exists():
                print(now(),'stop request or deadline',w,offset,flush=True);return
            count=min(a.batch,hi*17576-offset)
            res=e.run(w,offset,count,a.seed+ORDERS.index(w)*12345)
            if offset==lo*17576:validate(e,w,offset,res)
            parts.append(res)
            if a.pause:time.sleep(a.pause)
        res=np.concatenate(parts);sc=scores(res)
        i=np.argsort(-sc,kind='stable')[:a.keep]
        ids=i.astype('i4')+lo*17576
        tmp=d/(w+'.tmp.npz')
        np.savez(tmp,ids=ids,score=sc[i],boards=res[i,4:30],quantiles=np.percentile(sc,[50,90,99,99.9,99.99,100]))
        tmp.replace(d/(w+'.npz'))
        pt=plain(w,int(ids[0]),plugs(res[i[0],4:30]),ct,a.ref)
        print(now(),w,len(res),f'{time.time()-t:.2f}s',f'max={sc[i[0]]}',f'floor={sc[i[-1]]}',ids[0],pt,flush=True)
    print(now(),'done',time.time()-start_time,flush=True)
if __name__=='__main__':main(arguments())

