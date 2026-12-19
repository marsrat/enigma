"""Conditional local search around selected fixed machine settings.
Enumerate all boards with >=10-radius *pairs* shared with the input.
Require the physical indicator. Screen the exact machine reading on three
objectives. Rescore selected boards using independent lexical metrics.
A strong crib agreement on its own is not an independent observation.
"""
from rank import *
from wire import Wire,wire_metrics
from peer import lookup
import qgram,math,time,datetime as dt,sys,collections,itertools
from search import now
api=C.CDLL(str(ROOT/'build/radius.dll')).radius
api.argtypes=[i]*3+[v]*11;api.restype=i
result=np.dtype([('s','i4'),('p','u1',26),('matches','u1'),('new','u1')]);assert result.itemsize==32
Q='q-.22-.36-.1-.24-.38-.38-25-.15'
def predictions(pairs,n):
    def count(x,k):
        if k<0 or x<2*k:return 0
        return math.factorial(x)//(math.factorial(x-2*k)*2**k*math.factorial(k))
    ans=[]
    for j in range(n+1):
        u=pairs-10+j
        if u<0:ans.append(0);continue
        # 10-j retained pairs. Inclusion-exclusion bars every removed
        # original pair from being inserted again.
        ans.append(math.comb(pairs,u)*sum((-1)**d*math.comb(u,d)*count(6+2*j-2*d,j-d) for d in range(u+1)))
    return ans
def local(w,ring,st,p,ct,ind,term,depth,q,ref='B',cap=1800):
    g,e=ind.split();n=len(ct);assert len(term)==n and set(term)<=set(ABC+'.')
    scr=scrambler(w,ref);idx=index(w,ring,st,n)
    t=scr[rows(idx,n)];he=scr[[676*x+26*y+z for x,y,z in path(w,ring,g,3)]]
    old=np.array(board(p),'u1');m=int((old>np.arange(26)).sum())
    enc=np.array(num(e),'u1');start=np.array(num(st),'u1')
    c=np.array([ABC.index(x) if x!='-' else 26 for x in ct],'u1')
    word=np.array([ABC.index(x) if x!='.' else 255 for x in term],'u1')
    out=np.zeros((3,cap),result);stats=np.zeros((depth+1,2),'i8');used=np.zeros(3,'i4')
    assert api(n,depth,cap,*ptr(old,he,start,enc,t,c,q,word,out,stats,used))==0
    assert stats[:,0].tolist()==predictions(m,depth),(stats,m,predictions(m,depth))
    top=[]
    for j,k in enumerate(used):
        assert k==min(cap,stats[:,1].sum())
        a=out[j,:k];top.append(a[np.argsort(-a['s'],kind='stable')])
    return stats,top
def review(tag,w,ring,st,p,term,depth,alg,cfg,cap=1400,check=None):
    source=lookup(tag);ct=source['ct'];ind=source['ind'];ref='B';n=len(ct)
    term=term.ljust(n,'.');assert len(term)==n
    idx=index(w,ring,st,n);g,e=ind.split()
    stamp=time.time()
    stat,top=local(w,ring,st,p,ct,ind,term,depth,cfg,ref,cap)
    total,valid=stat.sum(0).tolist()
    obj=dict(tag=tag,order=w,ring=ring,start=st,plug=p,ct=ct,indicator=ind,
        prefix=term,depth=depth,original=crypt(w,ring,st,p,ct),tried=total,fit=valid,by_depth=stat.tolist())
    print(now(),tag,w,ring,st,'r',depth,'tested',total,'fit',valid,'in',round(time.time()-stamp,2),flush=True)
    if not valid:return obj
    hits={}
    for metric,items in enumerate(top):
        for h in items:
            ident=bytes(h['p']);entry=hits.setdefault(ident,[int(h['new']),int(h['matches']),int(h['s'])-[0,44,100000][metric]*int(h['matches'])])
            assert int(h['s'])==entry[2]+[0,44,100000][metric]*entry[1]
    b=np.frombuffer(b''.join(hits),'u1').reshape(-1,26);ids=np.full(len(b),idx,'i4');info=np.array(list(hits.values()))
    raw=decipher(w,ct,ids,b,ref)
    assert np.all((b>np.arange(26)).sum(1)==10)
    assert np.all(10-(((b==board(p))&(b>np.arange(26))).sum(1))==info[:,0])
    assert np.all((raw==np.array([ABC.find(x) for x in term])).sum(1)==info[:,1])
    assert np.all(b[np.arange(len(b))[:,None],b]==np.arange(26))
    import peer
    assert np.all(peer.decodeind(w,np.full(len(b),namecode(ring),'i4'),b,ind,ref)==namecode(st))
    if check:
        assert bytes(board(check)) in hits,('missing true board',tag)
    a=alg.apply_wire(w,ref,raw,ids,b)
    sc=wire_metrics(a)
    sc['language']=rank_matrix(features(raw),np.zeros((len(raw),4),'i4'))['language']
    sc['quad']=info[:,2];sc['target']=info[:,1]*100000+info[:,2];sc['mixed']=44*info[:,1]+info[:,2]
    sc['joint']=sc['language']+.49*sc['adjusted']+.7*info[:,1]
    best={}
    for lab,f in sc.items():
        favored=[]
        for k in np.argsort(-f)[:14]:
            reading=strpt(raw[k]);pl=plugs(b[k])
            if len(favored)<2:
                assert external(w,ring,g,pl,st)==e
                assert external(w,ring,st,pl,reading)==ct
                assert qgram.check(reading,cfg)==int(info[k,2])
            favored.append([round(float(f[k]),3),reading,pl,*info[k].tolist()])
        best[lab]=favored
        if lab in ['quad','target','joint']:print(lab,*favored[0],flush=True)
    obj.update(winners=best,retained=len(hits),seconds=time.time()-stamp)
    return obj
def tests():
    import cribs
    q=qgram.table(Q);alg=Wire(4500,.19)
    for target in ['JBIYH','AWTZK']:
        m=json.loads((ROOT/'data/controls.json').read_text())[target]
        p=m['plug'];w=m['w'];r=m['ring'];st=m['st'];ct=m['ct'];ind=m['ind']
        truept=m['pt'];n=len(ct);term=truept[:15].replace('-','.').ljust(n,'.')
        sec=p.split();ex=' '.join([sec[0][0]+sec[1][0],sec[0][1]+sec[1][1]]+sec[2:])
        rr=review(target,w,r,st,ex,term,2,alg,q,cap=40000,check=p)
        for depth in [0,1,2]:
            stats,z=local(w,r,st,p,ct,ind,term,depth,q,cap=40000)
            oracle=set()
            for keep in itertools.combinations(sec,10-depth):
                cut=board(' '.join(keep));hit=np.zeros(1,cribs.hitdt);hit[0]['pairs']=10-depth
                hit[0]['p']=[255 if k==x else x for k,x in enumerate(cut)]
                for ids,b in cribs.expand(hit):
                    import peer
                    match=peer.decodeind(w,np.full(len(b),namecode(r),'i4'),b,ind,'B')==namecode(st)
                    oracle.update(map(bytes,b[match]))
            assert oracle==set(map(bytes,z[0]['p']))
        for skip in [1,2,3]:
            s=' '.join(sec[skip:]);stats,z=local(w,r,st,s,ct,ind,term,skip,q,cap=40000)
            assert bytes(board(p)) in set(map(bytes,z[0]['p']))
        print('Control and exact expansion checks passed',target)
if __name__=='__main__':
    if sys.argv[1]=='test':tests();sys.exit()
    tag,filename=sys.argv[1:3]
    end=dt.datetime.fromisoformat(sys.argv[3] if len(sys.argv)>3 else '2026-12-19T00:17:00+00:00').timestamp()
    src=ROOT/'data'/filename;d=ROOT/'results'/tag;d.mkdir(exist_ok=True)
    lines=[s for s in src.read_text().splitlines() if s.strip() and not s.startswith('#')]
    cfg=dict(source=filename,lines=lines,model=Q)
    meta=d/'inputs.json'
    if meta.exists():assert json.loads(meta.read_text())==cfg
    else:meta.write_text(json.dumps(cfg,indent=2))
    alg=Wire(4500,.19);q=qgram.table(Q)
    for ix,line in enumerate(lines):
        if time.time()>=end or (d/'STOP').exists():break
        out=d/f'cand{ix:04d}.json'
        if out.is_file():continue
        label,w,r,st,n,term,p=line.split(maxsplit=6)
        v=review(label,w,r,st,p,term,int(n),alg,q)
        tmp=out.with_suffix('.part');tmp.write_text(json.dumps(v,indent=1));tmp.replace(out)
    saved=[json.loads(f.read_text()) for f in sorted(d.glob('cand*.json'))]
    summary=dict(done=len(saved),planned=len(lines),tested=sum(v['tried'] for v in saved),fits=sum(v['fit'] for v in saved))
    print(summary,flush=True)
    (d/'summary.json').write_text(json.dumps(summary,indent=2))

