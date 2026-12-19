"""Test a new alignment for every trial board, using four-grams.
Gaps are counts of original body slots preceding insertions. Insertions
can coincide, fall next to original holes, or lie at either end.
Like jgap, this is a conditional experiment, not a restoration.
"""
import drift
Q='q-.22-.36-.1-.24-.38-.38-25-.15'
from rank import *
from search import sha,now
from peer import lookup
import qgram,anchor,concurrent.futures as cf
dll=C.CDLL(str(ROOT/'build/gapfix.dll')).repair
dll.argtypes=[i,i]+[v]*9+[i,i]+[v]*6;dll.restype=None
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
    gaps=np.empty((len(bs),2),'i4');text=np.empty((len(bs),len(inputs[2])),'u1')
    dll(len(bs),len(inputs[2]),*ptr(*inputs,ids,rings,starts,bs),rounds,lo,*ptr(sc,p,mode,stats,gaps,text))
    assert (sc>=-1).all()
    return sc,p,mode,stats,gaps,text
def value(pt,q):
    v=(len(pt)-5)*105
    for r in pt.split('-'):
        x=num(r)
        for a,b,c,d in zip(x,x[1:],x[2:],x[3:]):
            v+=int(q[((26*a+b)*26+c)*26+d])-105
    return v
def verify(w,ct,ind,ref,q,ids,rings,starts,sc,bs,gaps,pt):
    g,c=ind.split()
    for j in list(np.where(sc>=0)[0][:2])+[int(sc.argmax())]:
        if sc[j]<0:continue
        ring=display(rings[j]);start=letters(starts[j]);p=plugs(bs[j])
        assert len(p)==29 and np.array_equal(board(p),bs[j])
        assert index(w,ring,start,len(ct)+2)==ids[j]
        assert external(w,ring,g,p,c,ref)==start
        full=drift.missing(ct,*gaps[j])
        plain=crypt(w,ring,start,p,full,ref)
        assert strpt(pt[j])==plain
        assert value(plain,q)==sc[j] and external(w,ring,start,p,plain,ref)==full
def exhaustive(rows,c,p,q):
    n=len(c);k=n+2
    x,y=np.triu_indices(n+1)
    col=np.arange(k)[None,:]
    pos=(col-(col>=x[:,None])-(col>y[:,None]))
    z=c[pos.clip(0,n-1)].copy()
    z[(col==x[:,None])|(col==y[:,None]+1)]=26
    u=p[rows[col,p[z.clip(0,25)]]].astype('i4');u[z==26]=26
    a,b,d,e=(u[:,i:i+k-3] for i in range(4))
    f=q[(((a*26+b)*26+d)*26+e).clip(0,26**4-1)].astype('i4')-105
    f[(a==26)|(b==26)|(d==26)|(e==26)]=0
    v=f.sum(1)+(n-3)*105
    return v.max(),len(x)
def tests():
    rng=np.random.default_rng(92635);q=qgram.table(Q);total=0
    a=C.CDLL(str(ROOT/'build/gapfix.dll')).score_one
    a.argtypes=[i]+[v]*6;a.restype=i
    for j in range(140):
        n=j%39+4 if j<132 else 107
        w=ORDERS[j%60];ref='BC'[j%2];ix=int(rng.integers(17576*len(schedules(n+2)[0])))
        scr=scrambler(w,ref)[rows(ix,n+2)].copy()
        c=rng.integers(0,26,size=n,dtype='u1');c[rng.random(n)<[0,.02,.15,.45][j%4]]=26
        p=np.arange(26,dtype='u1');s=rng.permutation(26)[:20]
        p[s]=s.reshape(-1,2)[:,::-1].ravel()
        gp=np.empty(2,'i4');pt=np.empty(n+2,'u1')
        score=a(n+2,*ptr(scr,c,q,p,gp,pt))
        opt,k=exhaustive(scr,c,p,q);total+=k
        assert score==opt==value(strpt(pt),q),(j,n,score,opt,gp)
        raw=drift.missing(strpt(c),*gp)
        assert plain(w,ix,plugs(p),raw,ref)==strpt(pt)
    print('All 140 cases agree with explicit enumeration over',total,'insertion pairs.')
    m=json.loads((ROOT/'data/controls.json').read_text())['DEROP'];w=m['w'];ind=m['ind']
    ct=''.join(ch for j,ch in enumerate(m['ct'][:109]) if j not in (36,72))
    ids=np.array([index(w,m['ring'],m['st'],109)],'i4')
    rings=np.array([namecode(m['ring'])],'i4');starts=np.array([num(m['st'])],'u1')
    true=np.array(board(m['plug']),'u1');bs=true[None,:].copy();bs[0,[1,8]]=[1,8]
    sc,p,mode,stats,gaps,pt=repair(setup(w,ct+'--',ind,'B',q),ids,rings,starts,bs,1,8)
    verify(w,ct,ind,'B',q,ids,rings,starts,sc,p,gaps,pt)
    assert np.array_equal(p[0],true)
    print('Restored a removed DEROP plug and ranked the alignment',gaps[0].tolist(),'score',sc[0],strpt(pt[0]))
    assert gaps.tolist()==[[36,71]]
def one(a,d,options,f,until):
    t=time.time();w=f.stem
    ct=options['ct'];ind=options['ind'];ref=options['ref'];q=qgram.table(Q)
    args=setup(w,ct+'--',ind,ref,q)
    with np.load(f) as z:
        pa=z['physical'][:a.limit or None];ids=z['ids'][:len(pa)];bs=z['boards'][:len(pa)];old=z['score'][:len(pa)]
    rings,starts=physical(options,pa);out=[];stats=np.zeros(2,'i8')
    for j in range(0,len(ids),a.chunk):
        if time.time()>until or (d/'STOP').exists():return
        sl=slice(j,j+a.chunk)
        sc,p,mode,s,gaps,pt=repair(args,ids[sl],rings[sl],starts[sl],bs[sl],a.rounds,a.low)
        out.append((sc,p,mode,gaps,pt));stats+=s
    sc,p,mode,gaps,pt=[np.concatenate(z) for z in zip(*out)]
    verify(w,ct,ind,ref,q,ids,rings,starts,sc,p,gaps,pt)
    keep=np.flatnonzero(sc>=0)
    if a.changed:keep=keep[(p[keep]!=bs[keep]).any(1)]
    best=keep[np.argsort(-sc[keep],kind='stable')[:a.keep or None]]
    if not len(best):raise ValueError((w,'no output'))
    tmp=d/(w+'.tmp.npz')
    np.savez(tmp,ids=ids[best],physical=pa[best],score=sc[best]+300000,boards=p[best],
        gaps=gaps[best],text=pt[best],source_index=best.astype('i4'),mode=mode[best],parent_score=old[best],tried=stats,solvable=len(keep),parents=len(ids))
    tmp.replace(d/(w+'.npz'))
    print(now(),w,len(ids),*stats,len(keep),len(best),sc[best[0]],strpt(pt[best[0]]),round(time.time()-t,2),flush=True)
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
    assert options['paths']=='physical-drift'
    options.update(gap_quad=Q,repair_args={k:v for k,v in vars(a).items() if k not in ('until','threads','chunk')},
                   repair_src=sha(ROOT/'src/gapfix.c'),repair_py=sha(ROOT/'src/gapfix.py'))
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
