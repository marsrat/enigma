"""Check whether any retained key across one message unlocks other
traffic by indicator. A control never counts as solving a target.
The two parts of a multipart message are excellent joint tests.
Do not silently treat the *absence* of a hit as evidence of different nets.
"""
from rank import *
import argparse
def lookup(k):
    if k in messages():return messages()[k]
    twins=json.loads((ROOT/'data/twin.json').read_text())
    if k in twins:
        m=twins[k]
        return dict(ct=''.join(''.join(m['lines']).split()),ind=m['ind'])
    return json.loads((ROOT/'data/controls.json').read_text())[k]
def decodeind(w,r,b,ind,ref):
    g,enc=ind.split();seq=np.array(list(path(w,'AAA',g,3)),'i4')
    scr=scrambler(w,ref)
    dims=np.array([676,26,1],'i4')
    ring=r[:,None]//dims%26
    ib=b[:,num(enc)]
    rows=((seq[None,:,:]-ring[:,None,:])%26)@dims
    starts=b[np.arange(len(b))[:,None],scr[rows,ib]]
    return starts.astype('i4')@dims
@functools.lru_cache(300)
def mapping(n):
    a=np.empty((26,26,3),'i4')
    for ix,rows in enumerate(schedules(n)[1]):
        for m,r,dl,dm in rows:a[m,r]=(ix*17576,dl,dm)
    return a
def project(w,n,r,st):
    l,m,f=st//676,st//26%26,st%26
    s,dl,dm=mapping(n)[(m-NOTCH[w[1]])%26,(f-NOTCH[w[2]])%26].T
    return (s+((l-r//676+dl)%26)*676+((m-r//26%26+dm)%26)*26+(f-r)%26).astype('i4')
def process(w,r,b,m,ref='B'):
    st=decodeind(w,r,b,m['ind'],ref)
    ids=project(w,len(m['ct']),r,st)
    pt=decipher(w,m['ct'],ids,b,ref)
    for i in range(min(2,len(st))):
        decoded=crypt(w,display(r[i]),m['ind'][:3],plugs(b[i]),m['ind'][4:],ref)
        assert display(st[i])==decoded
        assert ids[i]==index(w,display(r[i]),decoded,len(m['ct'])),(w,display(r[i]),decoded,len(m['ct']),ids[i],index(w,display(r[i]),decoded,len(m['ct'])),st[i])
        assert strpt(pt[i])==crypt(w,display(r[i]),decoded,plugs(b[i]),m['ct'],ref)
    return st,pt
def enumerate_rings(w,z,src,ref):
    ids=z['ids'];b=z['boards'];n=len(src['ct']);ind=src['ind']
    hits=testind(w,n,ids,b,ind,ref);ok=hits[:,0]>0
    ix=np.flatnonzero(ok);rings=hits[ok,3].copy();starts=hits[ok,2].copy()
    extra=[]
    for j in np.flatnonzero(hits[:,0]>1):
        for ring,win,err in recover(w,ids[j],plugs(b[j]),n,ind,ref):
            if namecode(ring)!=hits[j,3]:extra.append((j,namecode(ring),namecode(win)))
    if extra:
        p,u,v=np.array(extra,'i4').T
        ix=np.r_[ix,p];rings=np.r_[rings,u];starts=np.r_[starts,v]
    assert len(ix)==hits[:,0].sum()
    assert np.all(ids[ix]==project(w,n,rings,starts))
    return ix,rings,starts,b[ix]
def run(a):
    d=ROOT/'results'/a.tag
    opt=json.loads((d/'settings.json').read_text())
    source=opt['target'];orig=lookup(source);ref=opt.get('ref','B')
    src=dict(ct=opt['ct'],ind=orig['ind'])
    if (d/'settings.json').exists() and 'mu' in opt:src['ct']+='--'
    peers={k:lookup(k) for k in a.targets};leaders=[];total=0;nt=0
    for f in sorted(d.glob('???.npz')):
        w=f.stem
        with np.load(f) as z:
            ix,r,st,b=enumerate_rings(w,z,src,ref)
            total+=len(z['ids']);nt+=len(ix)
        if not len(ix):continue
        for label,m in peers.items():
            st1,t=process(w,r,b,m,ref)
            v=features(t);dummy=np.zeros((len(v),4),'i4')
            for method,values in rank_matrix(v,dummy).items():
                if method not in ('language','quad','repeat','word'):continue
                for j in np.argsort(-values)[:6]:
                    leaders.append((label,method,round(float(values[j]),3),w,display(r[j]),display(st[j]),display(st1[j]),strpt(t[j]),plugs(b[j])))
    out=[f'{a.tag} {source} -> {",".join(peers)}. {total} retained path/board pairs, {nt} physical settings. None verified by score alone.']
    print(out[0]);seen=set()
    for label in peers:
        for method in ('language','quad','repeat','word'):
            for j,rec in enumerate(sorted((x for x in leaders if x[:2]==(label,method)),key=lambda x:-x[2])[:40]):
                line=' '.join(map(str,rec));out.append(line)
                if j<a.show and rec[7] not in seen:print(line);seen.add(rec[7])
    (d/('peers-'+'-'.join(peers)+'.txt')).write_text('\n'.join(out)+'\n')
def test():
    ctl=json.loads((ROOT/'data/controls.json').read_text())
    rng=np.random.default_rng(55223);checked=direct=0
    for key,m in ctl.items():
        w=m['w'];n=len(m['ct']);pin=namecode(m['ring'])
        r=rng.integers(0,17576,size=26,dtype='i4');r[0]=pin
        b=np.array([board(m['plug'])]+[board(letters(rng.permutation(26)[:20])) for _ in range(len(r)-1)],'u1')
        start,text=process(w,r,b,m)
        assert display(start[0])==m['derived']
        if m['derived']==m['st']:
            assert strpt(text[0])==m['pt'];direct+=1
        for i in range(1,len(r)):
            p=plugs(b[i]);rd=display(r[i]);st=display(start[i])
            assert st==crypt(w,rd,m['ind'][:3],p,m['ind'][4:])
            assert strpt(text[i])==crypt(w,rd,st,p,m['ct'])
            checked+=1
    print(direct,'direct readings and',checked,'random cross-indicator trials matched')
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('targets',nargs='+');p.add_argument('--show',type=int,default=1)
        run(p.parse_args())

