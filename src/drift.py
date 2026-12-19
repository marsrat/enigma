"""Two-insertion sensitivity analysis for RXPSB and controls.
No imputation is treated as observed. Separate from literal body searches.
For each proposed board a dynamic program maximizes the sum of trigram
log scores over n+2 positions with precisely two extra erasures inserted.
Only intact three-letter windows score above or below the neutral baseline.
"""
from stripe import *
import stripe,rank,ctypes as C
from rank import display,ptr,testind,features,strpt,rank_matrix
fn=C.CDLL(str(ROOT/'build/drift.dll')).score_drift
I=C.c_int;v=C.c_void_p
fn.argtypes=[I,v,v,v,v,v,I,v,I,v,v];fn.restype=None
def solve(w,ids,b,ct,ng,mu,ref='B'):
    n=len(ct);assert n<=250
    st=schedules(n+2)[0];scr=scrambler(w,ref)
    codes=np.array([ABC.index(c) if c!='-' else 26 for c in ct],'u1')
    info=np.empty((len(ids),3),'i4');pt=np.empty((len(ids),n+2),'u1')
    fn(len(ids),*ptr(ids,b,st,scr,codes),n,ng.ctypes.data,mu,*ptr(info,pt))
    return info,pt
def missing(s,x,y):
    assert 0<=x<=y<=len(s)
    return s[:x]+'-'+s[x:y]+'-'+s[y:]
def value(s,ng,mu):
    # s has two extra positions relative to the observed grid.
    acc=mu*(len(s)-4)
    for part in s.split('-'):
        a=num(part)
        for x,y,z in zip(a,a[1:],a[2:]):acc+=int(ng[(26*x+y)*26+z])-mu
    return acc
def assertbest(w,ids,bs,ct,ng,mu,ref='B',full=False):
    inf,pt=solve(w,ids,bs,ct,ng,mu,ref)
    for i,(sc,x,y) in enumerate(inf):
        b=plugs(bs[i]);idx=int(ids[i]);n=len(ct)
        chosen=missing(ct,x,y);decr=strpt(pt[i])
        assert plain(w,idx,b,chosen,ref)==decr
        assert value(decr,ng,mu)==sc,(x,y,sc,value(decr,ng,mu))
        if full:
            best=max(value(plain(w,idx,b,missing(ct,x0,y0),ref),ng,mu) for x0 in range(n+1) for y0 in range(x0,n+1))
            assert best==sc,(sc,best,ct)
def tests():
    rng=np.random.default_rng(1006);ng=loadng()
    for n in [4,7,13,26,40]:
        w='352'
        for _ in range(3):
            ct=''.join((ABC+'----')[x] for x in rng.integers(0,30,size=n))
            ids=rng.integers(0,17576*len(schedules(n+2)[0]),size=4,dtype='i4')
            bs=np.array([board(letters(rng.permutation(26)[:20])) for i in ids],'u1')
            assertbest(w,ids,bs,ct,ng,95,full=True)
    print('60 random complete comparisons including every pair of gaps')
    m=json.loads((ROOT/'data/controls.json').read_text())
    for key in ['DEROP','GLPTL','JBIYH','NOEGP']:
        c=m[key];w=c['w'];p=c['plug'];t=c['ct'];n=len(t)
        x=n//4;y=2*n//3
        obs=t[:x]+t[x+1:y]+t[y+1:]
        ids=np.array([index(w,c['ring'],c['st'],n)],'i4');b=np.array([board(p)],'u1')
        assertbest(w,ids,b,obs,ng,84)
        inf,pt=solve(w,ids,b,obs,ng,84)
        print(key,'expected',x,y-1,'best',inf[0].tolist(),strpt(pt[0]))
def fragment(padded,hs,mu):
    ct=padded[:-2];n=len(ct);assert padded.endswith('--')
    s=schedules(n+2)[0][hs];rows=[]
    def offset(i):
        changes=[]
        for ph,d in enumerate(s[:,i]):
            d=int(d);desc=((d>>4)<<16)|((d&15)<<8)|((i+1)%26)
            if desc not in rows:rows.append(desc)
            v=rows.index(desc)
            if not changes or v!=changes[-1][1]:changes.append((ph,v))
        o=str(changes[-1][1]*26)
        for j in range(len(changes)-2,-1,-1):
            o=f'(phase<{changes[j+1][0]}?{changes[j][1]*26}:{o})'
        return o
    offsets=[offset(i) for i in range(n+2)]
    init=['int z0=0,z1=0,z2=0,g1=0,g2=0,t0,t1,t2,h;','int a0=0,b0=0,c0,a1=0,b1=0,c1,a2=0,b2=0,c2;']
    lines=init[:];k=0
    for i,ch in enumerate(ct):
        if ch=='-':k=0
        else:
            k+=1;lines.append(f'h=P({ABC.index(ch)});')
            for j in range(3):
                lines.append(f'c{j}=P(rot[{offsets[i+j]}+h]);')
                if k>=3:lines.append(f't{j}=ng[(a{j}*26+b{j})*26+c{j}]-{mu};')
                lines.append(f'a{j}=b{j};b{j}=c{j};')
        if i<2:continue
        if k<3:lines.append('t0=t1=t2=0;')
        lines.append('h=max(z0,max(z1,g1));z2=max(z2+t2,g2);z1=max(z1+t1,g1);g1=z0;g2=h;z0+=t0;')
    lines.append(f's={mu*(n-2)}+max(z0,max(max(z1,z2),max(g1,g2)));')
    return '\n    '.join(lines),np.array(rows,dtype='u4')
class Align(Stripe):
    def __init__(self,ct,hs,a,ng):
        self.mu=a.mu;self.raw=ct
        old=stripe.makecode
        stripe.makecode=lambda text,g:fragment(text,g,a.mu)
        try:super().__init__(ct+'--',hs,a,ng)
        finally:stripe.makecode=old
    def check(self,z,w,first):
        flat=z.reshape(-1,32);sc=scores(flat);nh=len(self.hs)
        ids=np.arange(len(flat),dtype='i4')
        ids=(ids%nh+self.hs[0])*17576+first+ids//nh
        bs=flat[:,4:30].copy()
        assert np.all(bs[np.arange(len(bs))[:,None],bs]==np.arange(26))
        assert np.all((bs>np.arange(26)).sum(1)<=10)
        inf,pt=solve(w,ids,bs,self.raw,self.ng,self.mu,self.a.ref)
        if not np.array_equal(inf[:,0],sc):
            j=np.where(inf[:,0]!=sc)[0][0]
            raise AssertionError((j,inf[j].tolist(),int(sc[j]),strpt(pt[j])))
        j=sc.argmax()
        assertbest(w,ids[j:j+1],bs[j:j+1],self.raw,self.ng,self.mu,self.a.ref)
def arg():
    p=argparse.ArgumentParser();p.add_argument('target');p.add_argument('tag')
    p.add_argument('--orders',default='ALL');p.add_argument('--ref',default='B')
    p.add_argument('--ct');p.add_argument('--lo',type=int,default=0)
    p.add_argument('--bench',action='store_true');p.add_argument('--cut',type=int,default=109)
    p.add_argument('--steps',type=int,default=3300);p.add_argument('--batch',type=int,default=192)
    p.add_argument('--reps',type=int,default=3);p.add_argument('--nc',type=int,default=0)
    p.add_argument('--tl',type=int,default=1);p.add_argument('--temp',type=float,default=118.)
    p.add_argument('--end',type=float,default=.15);p.add_argument('--seed',type=int,default=281641)
    p.add_argument('--keep',type=int,default=16000);p.add_argument('--wu',type=int,default=8);p.add_argument('--wb',type=int,default=8)
    p.add_argument('--model');p.add_argument('--mu',type=int,default=93)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    return p.parse_args()
def scan(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    ct=getcase(a.target,a.ct);ng=choose_ng(a);lo=a.lo
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    if a.bench:
        m=json.loads((ROOT/'data/controls.json').read_text())[a.target]
        w=m['w'];true=ct[:a.cut];k=len(true)
        x=k//4;y=2*k//3;ct=true[:x]+true[x+1:y]+true[y+1:]
        good=index(w,m['ring'],m['st'],k)
        lo=good//17576//26*26
    n=len(ct)+2;hi=min(lo+26,len(schedules(n)[0]));hs=list(range(lo,hi))
    cfg=dict(vars(a),ct=ct,lo=lo,hi=hi,ng_sha256=hashlib.sha256(ng.tobytes()).hexdigest(),src={p:sha(ROOT/'src'/p) for p in ['drift.py','stripe.cl','drift.c','stripe.py']})
    if a.bench:cfg.update(known=int(good),deleted=[x,y])
    meta=d/'settings.json'
    if meta.exists() and not a.bench:
        old=json.loads(meta.read_text())
        for k in cfg:
            if k not in ['until','orders','src']:assert old[k]==cfg[k]
    else:meta.write_text(json.dumps(cfg,indent=2))
    print(now(),a,ct,flush=True)
    e=Align(ct,hs,a,ng);until=dt.datetime.fromisoformat(a.until).timestamp()
    if a.bench:
        first=max(0,min(17576-a.batch,good%17576-a.batch//2))
        r=e.run(w,first,a.batch,a.seed,steps=30);e.check(r,w,first)
        for j in range(5):
            start=time.time()
            z=e.run(w,first,a.batch,a.seed+j*163461)
            elapsed=time.time()-start;e.check(z,w,first)
            flat=z.reshape(-1,32);ix=(good%17576-first)*len(hs)+hs.index(good//17576)
            sc=scores(flat);bs=flat[ix:ix+1,4:30].copy()
            inf,pt=solve(w,np.array([good],'i4'),bs,ct,ng,a.mu)
            print(now(),round(elapsed,3),round(17576*60/a.batch*elapsed,2),int(sum(sc>sc[ix])),inf[0].tolist(),plugs(bs[0]),strpt(pt[0]),flush=True)
        return
    for w in orders:
        if (d/(w+'.npz')).exists():continue
        t=time.time();part=[]
        for start in range(0,17576,a.batch):
            if time.time()>=until or (d/'STOP').exists():print(now(),'paused',w,start);return
            size=min(a.batch,17576-start)
            r=e.run(w,start,size,a.seed+ORDERS.index(w)*12345+lo*4567)
            if start==0:e.check(r,w,start)
            part.append(r)
        z=np.concatenate(part).reshape(-1,32);sc=scores(z)
        ix=np.argsort(-sc,kind='stable')[:a.keep]
        ids=(ix//len(hs)+(lo+ix%len(hs))*17576).astype('i4')
        boards=z[ix,4:30].copy()
        info,text=solve(w,ids,boards,ct,ng,a.mu,a.ref)
        assert np.array_equal(info[:,0],sc[ix])
        tmp=d/(w+'.tmp.npz')
        np.savez(tmp,ids=ids,boards=boards,score=info[:,0],gaps=info[:,1:],text=text)
        tmp.replace(d/(w+'.npz'))
        print(now(),w,len(z),round(time.time()-t,3),info[0].tolist(),strpt(text[0]),flush=True)
    print(now(),'done')
def review(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text())
    n=len(cfg['ct'])+2;ind=messages()[cfg['target']]['ind']
    leaders=[];cnt=0;ok=0
    for file in sorted(d.glob('???.npz')):
        w=file.stem
        with np.load(file) as z:
            ids=z['ids'];bs=z['boards'];text=z['text'];gaps=z['gaps'];sc=z['score']
        data=testind(w,n,ids,bs,ind,cfg['ref']);cnt+=len(ids);ok+=int(sum(data[:,0]>0))
        for label,f in rank_matrix(features(text),data).items():
            for j in np.argpartition(-f,12)[:12]:
                leaders.append((label,round(float(f[j]),2),w,int(ids[j]),int(sc[j]),display(data[j,3]),display(data[j,2]),gaps[j].tolist(),strpt(text[j]),plugs(bs[j])))
    out=[f'{tag} {cnt} retained boards, {ok} compatible with indicator. Two hypothetical extra erasures in each line.']
    print(out[0]);seen=set()
    for label in sorted(set(y[0] for y in leaders)):
        for k,x in enumerate(sorted((z for z in leaders if z[0]==label),key=lambda z:-z[1])[:100]):
            line=' '.join(map(str,x));out.append(line)
            if k<3 and x[-2] not in seen:print(line);seen.add(x[-2])
    (d/'review.txt').write_text('\n'.join(out)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='test':tests()
    elif sys.argv[1]=='review':review(sys.argv[2])
    else:scan(arg())
