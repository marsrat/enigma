"""Independent vector check of the conditional triplet audit in lxaudit.py.
No indicator filtering prior to forming the empirical null. A label on
a day or a raw roundtrip conveys no authentication of the guessed text.
"""
from lxaudit import *
import peer
from rank import display,namecode
def physical(w,ids,B,n,g,ref):
    # Generate all aliases for each path: member of relative notch
    # trajectory times initial left ring. Pack in chunks by count.
    seq,mem=schedules(n);p=np.array(list(path(w,'AAA',g,3)),dtype='i4')
    base=scrambler(w,ref);dims=np.array([676,26,1],dtype='i4');zs=np.arange(26,dtype='i4')
    for offset,ls in enumerate(mem):
        ix=np.flatnonzero(ids//17576==offset)
        if not len(ix):continue
        x,y,u,v=np.array(ls,dtype='i4').T
        mid=np.repeat((x+NOTCH[w[1]])%26,26);right=np.repeat((y+NOTCH[w[2]])%26,26)
        al=np.repeat(u,26);am=np.repeat(v,26)
        left=np.tile(zs,len(ls));k=len(left);part=max(1,180000//k)
        for j in range(0,len(ix),part):
            b=ix[j:j+part];f=ids[b,None]
            L=(f//676%26+left-al)%26;M=(mid-f//26%26+am)%26;R=(right-f%26)%26
            q=np.repeat(b,k)
            win=np.stack([L.ravel(),np.tile(mid,len(b)),np.tile(right,len(b))],axis=1)
            ring=np.stack([np.tile(left,len(b)),M.ravel(),R.ravel()],axis=1)
            row=((p[None,:,:]-ring[:,None,:])%26)@dims
            second=B[q[:,None],base[row,B[q[:,None],win]]]@dims
            yield q,ring,win@dims,second
def read_raw(d):
    raw=collections.defaultdict(Counter)
    for f in sorted(d.glob('*.npz')):
        with np.load(f) as z:
            for w in z.files:
                for h in z[w]:raw[w][(int(h['id']),bytes(h['p']))]+=1
    return raw
def check(tag,verify=False):
    d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text())
    assert cfg['target']=='LXACA' and cfg['orders']=='ALL' and cfg['at']==1 and len(cfg['hyp'])==20
    done={json.loads(r)['job'] for r in (d/'journal.jsonl').read_text().splitlines()}
    assert done==set(range(len(cfg['tasks'])))
    ct=cfg['ct'];g,enc=cfg['ind'].split();ref=cfg['ref'];hyp=cfg['hyp'];err=cfg['errors']
    raw=read_raw(d);stats={k:np.zeros(17576,'i8') for k in ('all','ring','ring+wheel')}
    wanted=namecode(enc);banned='WHJIRDBUL';avoid=np.isin(np.arange(26),num(banned))
    bodies=Counter();passed=[];normalized=0
    for w,items in sorted(raw.items()):
        ids=np.array([i for i,b in items],'i4');bs=np.frombuffer(b''.join(b for i,b in items),'u1').reshape(-1,26)
        assert np.all((bs>np.arange(26)).sum(1)==10)
        normalized+=len(ids);pt=decipher(w,ct,ids,bs,ref)
        changes=(pt!=num(hyp)).sum(1);assert np.all(changes<=err)
        bodies.update(changes.tolist());wheel=all(a!=b for a,b in zip(w,'354'))
        for q,r,s,e in physical(w,ids,bs,len(ct),g,ref):
            rr=~avoid[r].any(1)&(r[:,0]!=r[:,1])&(r[:,0]!=r[:,2])&(r[:,1]!=r[:,2])
            stats['all']+=np.bincount(e,minlength=17576);restricted=np.bincount(e[rr],minlength=17576)
            stats['ring']+=restricted
            if wheel:stats['ring+wheel']+=restricted
            for j in np.flatnonzero(e==wanted):
                i=q[j];wires=plugs(bs[i]);text=strpt(pt[i]);ring=letters(r[j]);start=display(s[j])
                assert crypt(w,ring,g,wires,start,ref)==enc==external(w,ring,g,wires,start,ref)
                assert crypt(w,ring,start,wires,text,ref)==ct==external(w,ring,start,wires,text,ref)
                alt=external(w,ring,start,wires,hyp,ref)
                diff=[dict(position=a+1,raw=x,guess=y,recorded_cipher=ct[a],guess_cipher=alt[a]) for a,(x,y) in enumerate(zip(text,hyp)) if x!=y]
                assert len(diff)==changes[i]
                passed.append(dict(status='UNVERIFIED HYPOTHESIS ONLY',w=w,ring=ring,start=start,ind=cfg['ind'],ref=ref,plugs=wires,pt=text,ct=ct,guess=hyp,guess_cipher=alt,differences=diff,ring_overlap=sorted(set(ring)&set(banned)),compatible_wheel=wheel,copies=items[(int(ids[i]),bytes(bs[i]))]))
    out={}
    for label,h in stats.items():
        k=int(np.count_nonzero(h))
        out[label]=dict(combinations=int(h.sum()),distinct_second_groups=k,fraction=k/17576,observed_matches=int(h[wanted]))
    assert len(passed)==out['all']['observed_matches']
    pairs=factorial(26)//(factorial(6)*2**10*factorial(10));clashes=sum(x==y for x,y in zip(hyp,ct))
    expectation=60*17576*pairs*sum(comb(20-clashes,j)*24**j for j in range(err-clashes+1))/25**(20-clashes)
    obj=dict(hyp=hyp,normalized=normalized,counts=out,approx_expectation=expectation,candidates=passed)
    if verify:
        saved=json.loads((d/'audit.json').read_text())
        for x in [saved,obj]:x['candidates'].sort(key=lambda v:json.dumps(v,sort_keys=True))
        assert obj==saved,(obj['counts'],saved['counts'])
    else:
        (d/'audit.json').write_text(json.dumps(obj,indent=2));np.savez(d/'triplets.npz',**stats)
    print(tag,'checked' if verify else 'computed',normalized,dict(bodies),out,'expected',round(expectation,2),flush=True)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='test':
        for tag in ['lx4','lx5','lx6']:check(tag,True)
    else:
        for tag in sys.argv[1:]:check(tag)

