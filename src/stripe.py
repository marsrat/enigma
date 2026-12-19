"""Group up to 26 schedules for one effective core together on the GPU.
Different phases mostly share the same rotors between middle-wheel advances.
This enables cheap sweeps with as few as one restart even for long messages.
"""
from search import *
def makecode(ct,hs):
    s=schedules(len(ct))[0][hs]
    rows=[];lines=[];k=0
    for i,cc in enumerate(ct):
        if cc=='-':k=0;continue
        changes=[]
        for ph,d in enumerate(s[:,i]):
            d=int(d)
            desc=((d>>4)<<16)|((d&15)<<8)|((i+1)%26)
            if desc not in rows:rows.append(desc)
            row=rows.index(desc)
            if not changes or row!=changes[-1][1]:changes.append((ph,row))
        offset=str(changes[-1][1]*26)
        for z in range(len(changes)-2,-1,-1):
            offset=f'(phase<{changes[z+1][0]}?{changes[z][1]*26}:{offset})'
        x,y,z='abc'[k%3],'abc'[(k+1)%3],'abc'[(k+2)%3]
        lines.append(f'{x}=P(rot[{offset}+P({ABC.index(cc)})]);')
        if k==1:lines.append('s+=ng[17576+26*a+b];')
        if k>=2:lines.append(f's+=ng[{y}*676+{z}*26+{x}];')
        k+=1
    return '\n    '.join(lines),np.array(rows,dtype='u4')
def getcase(name,ct=None):
    if ct:return ct
    if name in ('EHTSQ','GKVWS'):
        return ''.join(''.join(json.loads((ROOT/'data/twin.json').read_text())[name]['lines']).split())
    if name in messages():return messages()[name]['ct']
    return json.loads((ROOT/'data/controls.json').read_text())[name]['ct']
class Stripe:
    def __init__(self,ct,hs,a,ng):
        device=next(d for p in cl.get_platforms() for d in p.get_devices() if d.type & cl.device_type.GPU)
        self.ctx=cl.Context([device]);self.q=cl.CommandQueue(self.ctx)
        self.a=a;self.ct=ct;self.n=n=len(ct);self.ng=ng
        self.hs=hs;fragment,rows=makecode(ct,hs)
        nc=a.nc or min((device.local_mem_size-18252*a.tl)//(32*32*a.reps+26*len(rows)),1024//(32*a.reps))
        assert nc>0
        nt=32*a.reps*nc
        expect=nc*len(rows)*26+32*nt+18252*a.tl
        if expect>device.local_mem_size:raise ValueError(('shared',expect,device.local_mem_size))
        src=(ROOT/'src/stripe.cl').read_text().replace('// SCORE',fragment)
        opts=f'-DNT={nt} -DNC={nc} -DNROWS={len(rows)} -DREPS={a.reps} -DLEN={n} -DTL={a.tl} -DTABLE='+('local' if a.tl else 'global')
        self.prog=cl.Program(self.ctx,src).build(options=opts)
        self.kr=self.prog.stripe
        print(now(),device.name,'shared',self.kr.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE,device),
            'private',self.kr.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE,device),opts,'paths',hs[0],hs[-1],flush=True)
        self.gng=self.ro(ng);self.rows=self.ro(rows)
        self.nc=nc;self.nt=nt
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,(a.batch+nc)*26*32)
        self.w=None
    def ro(self,arr):return cl.Buffer(self.ctx,cl.mem_flags.READ_ONLY|cl.mem_flags.COPY_HOST_PTR,hostbuf=np.ascontiguousarray(arr))
    def run(self,w,first,count,seed,steps=None):
        a=self.a
        if self.w!=w:
            self.base=self.ro(scrambler(w,a.ref));self.w=w
        res=np.empty((count,26,32),'u1')
        for offset in range(0,count,a.batch):
            size=min(count-offset,a.batch);unit=self.nc
            padded=(size+unit-1)//unit*unit
            start=max(0,min(first+offset,17576-padded))
            trim=first+offset-start
            self.kr(self.q,(padded*32*a.reps,),(self.nt,),self.base,self.rows,self.gng,self.buf,
               np.uint32(start),np.uint32(seed),np.int32(steps or a.steps),np.float32(a.temp),np.float32(a.end))
            cl.enqueue_copy(self.q,res[offset:offset+size],self.buf,src_offset=trim*26*32,is_blocking=True)
        return res[:,:len(self.hs),:]
    def verify(self,res,w,first):
        a=self.a;flat=res.reshape(-1,32)
        sc=scores(flat)
        for i in [np.argmax(sc),*range(len(self.hs)),*range(0,len(sc),max(1,len(sc)//10))]:
            b=flat[i,4:30]
            assert np.all(b[b]==np.arange(26)) and np.sum(b>np.arange(26))<=10
            id=self.hs[i%len(self.hs)]*17576+first+i//len(self.hs)
            pt=plain(w,id,plugs(b),self.ct,a.ref)
            assert checkscore(pt,self.ng)==sc[i],(pt,checkscore(pt,self.ng),sc[i],b)
def args():
    p=argparse.ArgumentParser()
    p.add_argument('target');p.add_argument('tag');p.add_argument('--orders',default='ALL')
    p.add_argument('--ref',default='B');p.add_argument('--ct');p.add_argument('--paths',default='no')
    p.add_argument('--crop',type=int);p.add_argument('--bench',action='store_true');p.add_argument('--steps',type=int,default=2500)
    p.add_argument('--batch',type=int,default=768);p.add_argument('--nc',type=int,default=0)
    p.add_argument('--reps',type=int,default=2);p.add_argument('--tl',type=int,default=1)
    p.add_argument('--temp',type=float,default=105);p.add_argument('--end',type=float,default=0.15)
    p.add_argument('--seed',type=int,default=120304);p.add_argument('--keep',type=int,default=10000)
    p.add_argument('--wu',type=int,default=8);p.add_argument('--wb',type=int,default=8);p.add_argument('--model')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00');p.add_argument('--pause',type=float,default=0)
    return p.parse_args()
def run(a):
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    ct=getcase(a.target,a.ct)[:a.crop];n=len(ct);ng=choose_ng(a)
    opts=dict(vars(a),ct=ct,src={k:sha(ROOT/'src'/k) for k in ['search.py','paths.py','stripe.cl','stripe.py']})
    if a.model:opts['ng_sha256']=hashlib.sha256(ng.tobytes()).hexdigest()
    else:opts.pop('model',None)
    meta=d/'settings.json'
    if meta.exists() and not a.bench:
        old=json.loads(meta.read_text())
        for k in opts:
            if k not in ['until','pause','orders','src']:assert opts[k]==old[k],(k,opts[k],old[k])
    else:meta.write_text(json.dumps(opts,indent=2))
    print(now(),a,ct,flush=True)
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    table=schedules(n)[0];no=int(sum(table[:,-1]<16));total=len(table)
    lo,hi={'no':(0,no),'slow':(no,total),'all':(0,total)}.get(a.paths,(0,None))
    if hi is None:lo,hi=map(int,a.paths.split(':'))
    assert 0<=lo<hi<=total
    until=dt.datetime.fromisoformat(a.until).timestamp()
    if a.bench:
        hs=list(range(lo,min(lo+26,hi)))
        first=0;w=orders[0];good=None
        controls=json.loads((ROOT/'data/controls.json').read_text())
        if a.target in controls:
            case=controls[a.target];w=case['w'];good=index(w,case['ring'],case['st'],n)
            if good//17576 not in hs:hs=list(range(good//17576//26*26,min(good//17576//26*26+26,total)))
            first=max(0,min(17576-a.batch,good%17576-a.batch//2))
        e=Stripe(ct,hs,a,ng)
        res=e.run(w,first,a.batch,a.seed,steps=20)
        e.verify(res,w,first)
        for k in range(3):
            t=time.time()
            res=e.run(w,first,a.batch,a.seed+1234567*k)
            elapsed=time.time()-t
            e.verify(res,w,first)
            sc=scores(res.reshape(-1,32))
            print(f'{elapsed:.4f}s batch, {a.batch*len(hs)*a.reps*a.steps*n/1e9/elapsed:.2f} Gchar/s, {17576*60/a.batch*elapsed:.1f}s sweep, max {max(sc)}, p99.99 {np.percentile(sc,99.99):.0f}')
            if good is not None:
                i=(good%17576-first)*len(hs)+hs.index(good//17576)
                p=plugs(res.reshape(-1,32)[i,4:30])
                print('known position',good,sc[i],sum(sc>sc[i]),plain(w,good,p,ct,a.ref),p)
        return
    for start in range(lo,hi,26):
        hs=list(range(start,min(start+26,hi)));st=time.time()
        e=Stripe(ct,hs,a,ng)
        sub=d if hi-lo<=26 else d/f'block{start}'
        sub.mkdir(exist_ok=True)
        if d!=sub:(sub/'settings.json').write_text(json.dumps(dict(opts,paths=f'{start}:{hs[-1]+1}'),indent=2))
        for w in orders:
            if (sub/(w+'.npz')).exists():continue
            t=time.time();parts=[]
            for offset in range(0,17576,a.batch):
                if time.time()>until or (d/'STOP').exists():
                    print(now(),'stop request or deadline',w,offset,flush=True);return
                count=min(a.batch,17576-offset)
                res=e.run(w,offset,count,a.seed+ORDERS.index(w)*12345+start*65001)
                if offset==0:e.verify(res,w,offset)
                parts.append(res)
                if a.pause:time.sleep(a.pause)
            res=np.concatenate(parts).reshape(-1,32);sc=scores(res)
            i=np.argsort(-sc,kind='stable')[:a.keep]
            ids=(i//len(hs)+(start+i%len(hs))*17576).astype('i4')
            tmp=sub/(w+'.tmp.npz')
            np.savez(tmp,ids=ids,score=sc[i],boards=res[i,4:30],quantiles=np.percentile(sc,[50,90,99,99.9,99.99,100]))
            tmp.replace(sub/(w+'.npz'))
            pt=plain(w,int(ids[0]),plugs(res[i[0],4:30]),ct,a.ref)
            print(now(),w,len(res),f'{time.time()-t:.2f}s',f'max={sc[i[0]]}',f'floor={sc[i[-1]]}',ids[0],pt,flush=True)
        print(now(),start,'done',time.time()-st,flush=True)
if __name__=='__main__':run(args())

