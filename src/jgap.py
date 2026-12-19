"""Joint indicator and dynamic alignment with two extra erasures.
Observed dashes and every letter remain in place, apart from the two
explicitly recorded insertions. A demonstration of sensitivity to the
difference between grid size and stated message size.
"""
import jsearch,drift
from jsearch import *
def make(a,total):
    assert not a.guide and a.ct.endswith('--') and a.period>0
    ct=a.ct[:-2];n=len(ct);mu=a.mu
    lines=['int z0=0,z1=0,z2=0,g1=0,g2=0,t0,t1,t2,h;',
           'int a0=0,b0=0,c0,a1=0,b1=0,c1,a2=0,b2=0,c2;']
    k=0
    for i,ch in enumerate(ct):
        if ch=='-':k=0
        else:
            k+=1;lines.append(f'h=P({ABC.index(ch)});')
            for j in range(3):
                lines.append(f'c{j}=P(rot[{26*(i+j)}+h]);')
                if k>=3:lines.append(f't{j}=ng[(a{j}*26+b{j})*26+c{j}]-{mu};')
                lines.append(f'a{j}=b{j};b{j}=c{j};')
        if i<2:continue
        if k<3:lines.append('t0=t1=t2=0;')
        lines.append('h=max(z0,max(z1,g1));z2=max(z2+t2,g2);z1=max(z1+t1,g1);g1=z0;g2=h;z0+=t0;')
    lines.append(f's={mu*(n-2)}+max(z0,max(max(z1,z2),max(g1,g2)));')
    src=(ROOT/'src/joint.cl').read_text().replace('// BODY','\n    '.join(lines))
    src=src.replace('int a,b,c,s=0;','int s=0;').replace('rescore(pb,rot,gng+18252)','cur')
    head=''.join(f'#define E{k} {v}\n' for k,v in enumerate(num(a.ind.split()[1])))
    return head+f'#define GM 0\n#define BONUS {a.bonus}\n#define PERIOD {a.period}\n#define TOTAL {total}\n'+src
class GapEngine(JointEngine):
    def validate(self,off,res):
        a=self.a;w=self.w;sc=scores(res);raw=a.ct[:-2];g,enc=a.ind.split()
        wh=np.r_[np.argmax(sc),np.arange(0,len(sc),max(1,len(sc)//12)),len(sc)-1]
        ids=self.project(off+wh)
        inf,pt=drift.solve(w,ids,res[wh,4:30].copy(),raw,self.ng,a.mu,a.ref)
        for j,i in enumerate(wh):
            b=res[i,4:30]
            assert np.all(b[b]==np.arange(26)) and np.sum(b>np.arange(26))<=10
            p=plugs(b);st,ring=anchor.setting(self.phys[off+i],a.choices)
            assert index(w,ring,st,len(a.ct))==ids[j]
            val,x,y=inf[j];text=drift.strpt(pt[j])
            full=drift.missing(raw,int(x),int(y))
            assert crypt(w,ring,st,p,full,a.ref)==text
            assert drift.value(text,self.ng,a.mu)==val
            answer=crypt(w,ring,g,p,enc,a.ref)
            hits=sum(x==y for x,y in zip(answer,st))
            expected=100000*hits+val
            assert int(sc[i])==expected,(off,i,text,st,answer,sc[i],expected,b)
            if j==0:
                assert external(w,ring,g,p,enc,a.ref)==answer
                assert external(w,ring,st,p,text,a.ref)==full
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(parents=True,exist_ok=True)
    m=peer.lookup(a.target);ct=a.ct or m['ct'];a.ind=a.ind or m['ind'];a.paths='physical-drift'
    control=json.loads((ROOT/'data/controls.json').read_text()).get(a.target)
    if a.cut:
        assert control and a.bench
        s=ct[:a.cut];assert len(s)==a.cut and len(s)>40
        x,y=a.cut//3,2*a.cut//3
        z=list(s[:x]+s[x+1:y]+s[y+1:]);z[17]=z[-4]='-'
        ct=''.join(z)
        print('Test deletion offsets in shortened string',x,y-1)
    a.ct=ct+'--';a.guide=0
    a.choices=list(keyset(a.keys,a.ind))
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    if a.adjacent:orders=[w for w in orders if all(x!=y for x,y in zip(w,a.adjacent))]
    assert orders and all(w in ORDERS for w in orders)
    phys,nrings=enumerated(a)
    ng=choose_ng(a);src=make(a,len(phys))
    opts=dict(vars(a),ct=ct,nrings=nrings,grid=len(phys),ng_sha256=hashlib.sha256(ng.tobytes()).hexdigest(),
        kernel=hashlib.sha256(src.encode()).hexdigest(),
        src={k:sha(ROOT/'src'/k) for k in ['jgap.py','jsearch.py','joint.cl','drift.c','drift.py','paths.py']})
    opts['quad']=None
    if a.archive_winners:
        opts['src'].update({k:sha(ROOT/'src'/k) for k in ['compact.c','compact.py']})
    meta=d/'settings.json'
    if meta.exists() and not a.bench:
        old=json.loads(meta.read_text())
        for k in opts:
            if k not in ['until','pause','orders','src']:assert opts[k]==old[k],(k,opts[k],old[k])
    else:meta.write_text(json.dumps(opts,indent=2))
    print(now(),{k:v for k,v in opts.items() if k not in ('choices','src')},flush=True)
    print('grid',len(orders),'orders x',len(a.choices),'starts x',nrings,'rings =',len(phys)*len(orders),flush=True)
    start_time=time.time()
    e=GapEngine(a,ng,np.array([],dtype='u1'),src,phys)
    if a.bench:
        w=control['w'] if control else orders[0];e.prepare(w);target=0
        if control:
            x,y,z=[-v%26 for v in num(control['ring'])]
            key=a.choices.index(control['st'])*17576+676*x+26*y+z
            target=int(np.flatnonzero(phys==key)[0])
        count=min(a.batch,len(phys));off=max(0,min(target-count//2,len(phys)-count))
        e.validate(off,e.batch(off,count,43,a.seed))
        e.validate(len(phys)-count,e.batch(len(phys)-count,count,112,a.seed+121))
        for j in range(a.trials):
            t=time.time();res=e.batch(off,count,a.steps,a.seed+23949*j);elapsed=time.time()-t
            e.validate(off,res)
            sc=scores(res);i=target-off;st,ring=anchor.setting(phys[target],a.choices)
            p=plugs(res[i,4:30])
            inf,pt=drift.solve(w,e.project(np.array([target])),res[i:i+1,4:30].copy(),ct,ng,a.mu,a.ref)
            print(f'{elapsed:.4f}s, {count*a.reps*a.steps*e.n/1e9/elapsed:.2f} Gchar/s, {len(phys)*len(orders)/count*elapsed:.1f}s sweep, exact header {np.sum(sc>=300000)}, max {max(sc)} target {sc[i]}',w,ring,st,p,drift.strpt(pt[0]),inf[0].tolist(),bool(control and control['plug']==p),flush=True)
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
        res=np.concatenate(parts);sc=scores(res)
        e.validate(0,res)
        i=np.argsort(-sc,kind='stable')[:a.keep]
        ids=e.project(i);hist=np.bincount(sc//100000,minlength=4)
        tmp=d/(w+'.tmp.npz')
        inf,pt=drift.solve(w,ids,res[i,4:30].copy(),ct,ng,a.mu,a.ref)
        assert np.array_equal(inf[:,0],sc[i]%100000)
        if a.archive_winners:
            # Keep the terminal winner at every physical setting. Its two
            # optimal gap positions can be recomputed with drift.solve.
            import compact
            res[:,30]=(res[:,4:30]>np.arange(26,dtype='u1')).sum(1)
            compact.save(d,w,res[:,None,:])
        np.savez(tmp,ids=ids,physical=phys[i],score=sc[i],boards=res[i,4:30],header_hist=hist,quantiles=np.percentile(sc,[50,90,99,99.9,99.99,100]),text=pt,gaps=inf[:,1:].astype('u1'))
        tmp.replace(d/(w+'.npz'))
        st,ring=anchor.setting(phys[i[0]],a.choices)
        print(now(),w,len(res),f'{time.time()-t:.2f}s',f'heads={hist[3]}',f'max={sc[i[0]]}',f'floor={sc[i[-1]]}',ring,st,drift.strpt(pt[0]),inf[0,1:].tolist(),flush=True)
    print(now(),'done',time.time()-start_time,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--mu',type=int,default=102);p.add_argument('--cut',type=int,default=0)
    p.add_argument('--archive-winners',action='store_true')
    opt,sys.argv[1:]=p.parse_known_args()
    args=jsearch.parse();args.mu=opt.mu;args.cut=opt.cut;args.archive_winners=opt.archive_winners
    main(args)
