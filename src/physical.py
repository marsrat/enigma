"""Local repair at a fixed *physical* wheel/ring/start setup.
Use jsearch outputs as parents, test header first, then keep the
best 10-lead board per parent under the qgram model. Stochastic parents
make this an incomplete attack. A generated board is not a solution.
"""
from rank import *
from search import sha,now
from peer import lookup
import qgram,anchor,concurrent.futures as cf
dll=C.CDLL(str(ROOT/'build/physical.dll')).repair
dll.argtypes=[i,i]+[v]*9+[i,i]+[v]*4;dll.restype=None
def setup(w,ct,ind,ref,q):
    g,enc=ind.split()
    c=np.array([ABC.find(x) if x!='-' else 26 for x in ct],'u1')
    h=np.r_[np.array(list(path(w,'AAA',g,3))).ravel(),num(enc)].astype('u1')
    return scrambler(w,ref),schedules(len(ct))[0],c,h,q
def physical(params,arr):
    z=arr.astype('i4')%17576
    ring=((-z//1)%26+((-(z//26))%26)*26+((-(z//676))%26)*676).astype('i4')
    code=np.array([num(k) for k in params['choices']],'u1')
    starts=code[arr//17576].copy();return ring,starts
def repair(inputs,ids,rings,starts,bs,rounds,lo):
    p=np.empty_like(bs);sc=np.full(len(bs),-2,'i4');mode=np.empty(len(bs),'u1')
    stats=np.zeros(2,'i8')
    dll(len(bs),len(inputs[2]),*ptr(*inputs,ids,rings,starts,bs),rounds,lo,*ptr(sc,p,mode,stats))
    assert (sc>=-1).all()
    return sc,p,mode,stats
def verify(w,ct,ind,ref,q,ids,rings,starts,sc,bs):
    g,c=ind.split()
    for j in list(np.where(sc>=0)[0][:2])+[int(sc.argmax())]:
        if sc[j]<0:continue
        ring=display(rings[j]);start=letters(starts[j]);p=plugs(bs[j])
        assert len(p)==29 and np.array_equal(board(p),bs[j])
        assert index(w,ring,start,len(ct))==ids[j]
        assert external(w,ring,g,p,c,ref)==start
        pt=crypt(w,ring,start,p,ct,ref)
        assert qgram.check(pt,q)==sc[j] and external(w,ring,start,p,pt,ref)==ct
def tests():
    rng=np.random.default_rng(891)
    q=qgram.table('q-.22-.36-.1-.24-.38-.38-25-.15')
    n=full=0
    for lab,m in json.loads((ROOT/'data/controls.json').read_text()).items():
        if m['derived']!=m['st']:continue
        w=m['w'];ring=m['ring'];st=m['st'];ct=m['ct'];ref='B';ind=m['ind'];true=m['plug']
        b=np.array(board(true),'u1');ids=np.full(5,index(w,ring,st,len(ct)),'i4')
        d0,d1,d2=(-np.array(num(ring)))%26
        ar=np.full(5,17576+d0*676+d1*26+d2,'i4')
        rings,starts=physical({'choices':['XYZ',st]},ar)
        assert anchor.setting(ar[0],['XYZ',st])==(st,ring)
        assert display(rings[0])==ring and letters(starts[0])==st
        bs=np.tile(b,(5,1));a,b1,c,d=num(true.replace(' ','')[:4])
        u,v=rng.permutation(np.where(b==np.arange(26))[0])[:2]
        bs[1,a],bs[1,b1]=a,b1
        bs[2,a],bs[2,b1],bs[2,u]=u,b1,a
        bs[3,a],bs[3,c],bs[3,b1],bs[3,d]=c,a,d,b1
        bs[4,a],bs[4,b1],bs[4,u],bs[4,v]=a,b1,v,u
        sc,p,mode,stats=repair(setup(w,ct,ind,ref,q),ids,rings,starts,bs,1,8)
        assert stats[0]==4*361+28
        assert np.all(sc>=qgram.check(m['pt'],q)),(lab,sc)
        verify(w,ct,ind,ref,q,ids,rings,starts,sc,p)
        full+=int((p==b).all(axis=1).sum());n+=len(bs)
    print(now(),n,'controls with true board or a single edit. All scored at least as well as correct. Exact wins',full)
def one(a,d,options,f,until):
    t=time.time();w=f.stem
    ct=options['ct'];ind=options['ind'];ref=options['ref'];q=qgram.table(options['quad'])
    args=setup(w,ct,ind,ref,q)
    with np.load(f) as z:
        pa=z['physical'][:a.limit or None];ids=z['ids'][:len(pa)];bs=z['boards'][:len(pa)];old=z['score'][:len(pa)]
    rings,starts=physical(options,pa);out=[];stats=np.zeros(2,'i8')
    for j in range(0,len(ids),a.chunk):
        if time.time()>until or (d/'STOP').exists():return
        sl=slice(j,j+a.chunk)
        sc,p,mode,s=repair(args,ids[sl],rings[sl],starts[sl],bs[sl],a.rounds,a.low)
        out.append((sc,p,mode));stats+=s
    sc,p,mode=[np.concatenate(z) for z in zip(*out)]
    verify(w,ct,ind,ref,q,ids,rings,starts,sc,p)
    keep=np.flatnonzero(sc>=0)
    if a.changed:keep=keep[(p[keep]!=bs[keep]).any(1)]
    best=keep[np.argsort(-sc[keep],kind='stable')[:a.keep or None]]
    if not len(best):raise ValueError((w,'no output'))
    tmp=d/(w+'.tmp.npz')
    np.savez(tmp,ids=ids[best],physical=pa[best],score=sc[best]+300000,boards=p[best],
        source_index=best.astype('i4'),mode=mode[best],parent_score=old[best],tried=stats,solvable=len(keep),parents=len(ids))
    tmp.replace(d/(w+'.npz'))
    print(now(),w,len(ids),*stats,len(keep),len(best),sc[best[0]],plain(w,int(ids[best[0]]),plugs(p[best[0]]),ct,ref),round(time.time()-t,2),flush=True)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('tag');parser.add_argument('out',nargs='?')
    parser.add_argument('--threads',type=int,default=2);parser.add_argument('--rounds',type=int,default=1)
    parser.add_argument('--limit',type=int,default=0);parser.add_argument('--keep',type=int,default=0)
    parser.add_argument('--chunk',type=int,default=4000);parser.add_argument('--changed',action='store_true')
    parser.add_argument('--low',type=int,choices=[7,8,9,10],default=8)
    parser.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    a=parser.parse_args()
    if a.tag=='test':tests();return
    assert a.rounds>=1 and a.out and a.out!=a.tag
    parent=ROOT/'results'/a.tag;d=ROOT/'results'/a.out;d.mkdir(exist_ok=True)
    options=json.loads((parent/'settings.json').read_text())
    options.update(repair_args={k:v for k,v in vars(a).items() if k not in ('until','threads','chunk')},
                   repair_src=sha(ROOT/'src/physical.c'),repair_py=sha(ROOT/'src/physical.py'))
    meta=d/'settings.json'
    if meta.exists():assert json.loads(meta.read_text())==options
    else:meta.write_text(json.dumps(options,indent=2))
    until=dt.datetime.fromisoformat(a.until).timestamp()
    with cf.ThreadPoolExecutor(a.threads) as pool:
        results=[pool.submit(one,a,d,options,f,until) for f in sorted(parent.glob('???.npz')) if not (d/f.name).exists()]
        for r in results:r.result()
    total=np.zeros(5,'i8')
    for f in sorted(d.glob('???.npz')):
        with np.load(f) as z:total+=np.r_[z['parents'],z['tried'],z['solvable'],len(z['ids'])]
    print(now(),'parents tried fits filtered written',*total)
if __name__=='__main__':main()
