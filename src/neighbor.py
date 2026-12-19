"""One-step complete-board changes and exact completion of 8/9 leads.
Retain only simultaneous indicator matches and verify with slow code."""
from rank import *
import argparse,itertools,concurrent.futures as cf,ctypes as C
from peer import lookup,project,decodeind
from search import now
dll=C.CDLL(str(ROOT/'build/neighbor.dll'))
vp=C.c_void_p;ii=C.c_int
dll.makemasks.argtypes=[vp,vp,vp];dll.makemasks.restype=None
dll.nearby.argtypes=[ii,vp,vp,vp,vp,vp,vp,vp,ii,vp,ii,vp];dll.nearby.restype=ii
hit=np.dtype([('parent','i4'),('ring','i4'),('start','i4'),('p','u1',26),('type','u1'),('pad','u1')])
assert hit.itemsize==40
class Neighbor:
    def __init__(self,w,ref,n,ind):
        s,m=schedules(n);g,enc=ind.split()
        off=np.cumsum([0]+list(map(len,m)),dtype='i4')
        mem=np.array([((a+NOTCH[w[1]])%26,(b+NOTCH[w[2]])%26,al,am) for ls in m for a,b,al,am in ls],dtype='u1')
        seq=np.r_[np.array(list(path(w,'AAA',g,3))).ravel(),num(enc)].astype('u1')
        base=scrambler(w,ref);masks=np.empty((676,2,26,26),'u4')
        dll.makemasks(*ptr(base,seq,masks))
        p=np.arange(676,dtype='i4')[:,None]
        rows=((int(seq[0])-np.arange(26,dtype='i4'))%26*26+(int(seq[1])-p//26)%26)*26+(int(seq[2])-p%26)%26
        first=base[rows].copy()
        self.args=off,mem,masks,first,seq
        self.w=w;self.ref=ref;self.n=n;self.ind=ind
    def solve(self,ids,bs,low=8,cap=1000000):
        out=np.empty(cap,hit);tested=np.zeros(1,'i8')
        size=dll.nearby(len(ids),*ptr(ids,bs,*self.args),low,out.ctypes.data,cap,tested.ctypes.data)
        if size>cap:return self.solve(ids,bs,low,2*cap)
        return out[:size],int(tested[0])
    def verify(self,ids,output):
        if not len(output):return
        b=output['p'].copy();r=output['ring'].copy();st=output['start'].copy()
        assert np.all((b>np.arange(26)).sum(1)==10)
        assert np.all(b[np.arange(len(b))[:,None],b]==np.arange(26))
        assert np.all(st==decodeind(self.w,r,b,self.ind,self.ref))
        assert np.all(ids[output['parent']]==project(self.w,self.n,r,st))
def alternatives(p):
    a=[i for i in range(26) if p[i]==i]
    pairs=[(i,k) for i,k in enumerate(p) if k>i]
    def plug(ls):
        q=list(range(26))
        for i,j in ls:q[i]=j;q[j]=i
        return q
    if len(pairs)<10:
        import bombe
        v=[c if c!=i else 255 for i,c in enumerate(p)]
        for value in bombe.boards(v,10-len(pairs)):yield board(value)
    else:
        yield p
        for j,(x,y) in enumerate(pairs):
            for z in a:
                for i in [x,y]:yield plug(pairs[:j]+pairs[j+1:]+[(i,z)])
            for k in range(j):
                t,u=pairs[k]
                rem=[v for h,v in enumerate(pairs) if h not in [j,k]]
                yield plug(rem+[(x,t),(y,u)]);yield plug(rem+[(x,u),(y,t)])
def tests():
    m=messages()['EHSTQ'];n=len(m['ct']);rng=np.random.default_rng(57044)
    total=hits=0
    for w,ref in [('312','B'),('514','C')]:
        algo=Neighbor(w,ref,n,m['ind'])
        st=schedules(n)[0]
        for leads in [10,9,8,7]:
            ncases=1 if leads==7 else 6
            ids=rng.integers(0,len(st)*17576,size=ncases,dtype='i4');ids[0]=ids[0]%456976
            parents=np.array([board(letters(rng.permutation(26)[:2*leads])) for _ in ids],'u1')
            out,nt=algo.solve(ids,parents,low=leads,cap=5000);algo.verify(ids,out)
            per={10:211,9:28,8:630,7:13860}[leads]
            assert nt==len(ids)*per,(nt,leads,per)
            count=0;truth=set()
            for j,p in enumerate(parents):
                boards=np.array(list(alternatives(p)),'u1');assert len(boards)==per
                idx=np.full(len(boards),ids[j],'i4')
                oracle=testind(w,n,idx,boards,m['ind'],ref)
                count+=oracle[:,0].sum()
                for k in np.flatnonzero(oracle[:,0]):
                    truth.add((j,bytes(boards[k]),int(oracle[k,3]),int(oracle[k,2])))
            found={(int(a['parent']),bytes(a['p']),int(a['ring']),int(a['start'])) for a in out}
            assert count==len(out)==len(found) and truth<=found,(len(truth),len(found),count)
            total+=nt;hits+=count
    print(now(),total,'candidate boards cross-checked;',hits,'actual settings. B/C, completions and single exchanges.')
if __name__=='__main__' and sys.argv[1]=='test':tests()


def analyze(tag,w,a,d,cfg,m,until):
    t=time.time();ref=cfg['ref'];ct=cfg['ct'];ind=m['ind'];n=len(ct)
    drifted='mu' in cfg
    if drifted:
        import drift,search,hashlib
        n+=2
        table=search.choose_ng(argparse.Namespace(**cfg))
        assert hashlib.sha256(table.tobytes()).hexdigest()==cfg['ng_sha256']
    algo=Neighbor(w,ref,n,ind)
    data=np.load(d/(w+'.npz'));ids=data['ids'];bs=data['boards']
    if a.limit:ids=ids[:a.limit];bs=bs[:a.limit]
    if a.only:
        # Preserve source row numbers even when just one lead count is searched.
        source=np.flatnonzero(np.sum(bs>np.arange(26,dtype='u1'),axis=1)==a.only)
        ids=ids[source];bs=bs[source]
    else:source=np.arange(len(ids))
    winners=collections.defaultdict(list)
    total=count=weak=0;types=collections.Counter()
    for o in range(0,len(ids),a.batch):
        if time.time()>=until or (d/a.out/'STOP').exists():return
        u=ids[o:o+a.batch]
        result,tested=algo.solve(u,bs[o:o+a.batch],a.low,max(50000,len(u)*16))
        total+=tested;count+=len(result)
        if not len(result):continue
        algo.verify(u,result[:100])
        sets=u[result['parent']];b=result['p'].copy()
        if drifted:
            info,text=drift.solve(w,sets,b,ct,table,cfg['mu'],ref)
            drift.assertbest(w,sets[:1],b[:1],ct,table,cfg['mu'],ref)
        else:text=decipher(w,ct,sets,b,ref)
        att=np.ones((len(sets),4),'i4');att[:,1]=lazy()[result['start']]
        weak+=int((att[:,1]>0).sum())
        types.update(dict(zip(*[x.tolist() for x in np.unique(result['type'],return_counts=True)])))
        f=features(text)
        scoring=rank_matrix(f,att);del scoring['strict']
        if cfg['target'] in ('KLJBO','RXPSB'):
            banned='WHJIRDBUL' if cfg['target']=='KLJBO' else 'RGP'
            symbols=np.array([ABC.index(x) for x in banned])
            rings=result['ring'][:,None]//np.array([676,26,1])%26
            valid=(~np.isin(rings,symbols).any(1))&np.all(np.diff(np.sort(rings,axis=1),axis=1)>0,axis=1)
            scoring['rings']=scoring['language']+valid*100+att[:,1]*3
        for label,val in scoring.items():
            top=np.argpartition(-val,min(4,len(val)-1))[:4]
            keep=winners[label]
            for j in top:
                h=result[j]
                base=(round(float(val[j]),3),w,int(sets[j]),display(h['ring']),display(h['start']),int(h['type']),int(source[int(h['parent'])+o]),strpt(text[j]),plugs(b[j]))
                if drifted:base+=tuple(map(int,info[j,1:]))
                keep.append(base)
            if len(keep)>60:winners[label]=sorted(keep,reverse=True)[:10]
    leaders={k:sorted(z,reverse=True)[:10] for k,z in winners.items()}
    rec=dict(order=w,parents=len(ids),tested=total,valid=count,weak=weak,bytype=types,top=leaders,seconds=round(time.time()-t,3))
    fn=d/a.out/(w+'.json')
    fn.with_suffix('.part').write_text(json.dumps(rec))
    fn.with_suffix('.part').replace(fn)
    print(now(),tag,w,len(ids),total,count,weak,rec['seconds'],leaders.get('language',[[0]])[0][0],flush=True)
def report(d,sub):
    sums=collections.Counter();types=collections.Counter();z=collections.defaultdict(list)
    for f in sorted((d/sub).glob('???.json')):
        a=json.loads(f.read_text());sums['orders']+=1
        for k in ['parents','tested','valid','weak']:sums[k]+=a[k]
        types.update(a['bytype'])
        for k,x in a['top'].items():z[k]+=x
    out=[str(dict(sums)),str(dict(types)),'Type 0 unchanged, 1/2/3 added leads, 11 changed single endpoint, 12 uncrossing swap. All fit the source indicator. Scores are provisional.']
    print(out[0],out[1]);seen=set()
    for label in z:
        for j,row in enumerate(sorted(z[label],reverse=True)[:100]):
            line=label+' '+' '.join(map(str,row))
            out.append(line)
            if j<4 and row[7] not in seen:print(line);seen.add(row[7])
    (d/sub/'review.txt').write_text('\n'.join(out)+'\n')
def campaign(a):
    until=dt.datetime.fromisoformat(a.until).timestamp()
    models()
    for tag in a.tags:
        d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text());m=lookup(cfg['target'])
        # Drift searches have two extra unknown positions. The last two
        # fields of those reviews are counts of preceding observed slots.
        out=d/a.out;out.mkdir(exist_ok=True)
        j=out/'settings.json';options=dict(low=a.low,limit=a.limit)
        if a.only:options['only']=a.only
        if j.exists():assert json.loads(j.read_text())==options
        else:j.write_text(json.dumps(options))
        if not a.report:
            with cf.ThreadPoolExecutor(a.threads) as pool:
                tasks=[pool.submit(analyze,tag,f.stem,a,d,cfg,m,until) for f in sorted(d.glob('???.npz')) if not (out/(f.stem+'.json')).exists()]
                for f in tasks:f.result()
        report(d,a.out)
        if time.time()>=until:break
if __name__=='__main__' and sys.argv[1]!='test':
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+');p.add_argument('--out',default='repairs')
    p.add_argument('--report',action='store_true');p.add_argument('--threads',type=int,default=3)
    p.add_argument('--batch',type=int,default=8000);p.add_argument('--low',type=int,default=8)
    p.add_argument('--limit',type=int,default=0)
    p.add_argument('--only',type=int,choices=range(7,11),default=0)
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    campaign(p.parse_args())

