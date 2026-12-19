"""Anchored menus. The three letters of a candidate message start are
a crib at a *second* display on the same day. The operator first keys
them at the header's clear display. He then resets the windows to that
candidate and enters the body. Both share wheel order, rings and leads.

This is an exact search on a restricted list of starts, ring alphabet
and optional non-clash rule. Do not infer that all actual starts appear
on the list. Keeping indicator constraints inside the menu allows
shorter independent body guesses than the ordinary search.
"""
from cribs import *
import random
api=C.CDLL(str(ROOT/'build/anchor.dll')).anchor
api.argtypes=[vp,vp,ii,ii,vp,vp,ii,vp,vp,vp,ii];api.restype=ii
def proposed(which,ind):
    if which=='weak':
        choices=(ROOT/'sources/jbiyh/data/keys-strict.txt').read_text().split()
    elif which=='observed':
        choices=sorted({x['st'] for x in json.loads((ROOT/'data/controls.json').read_text()).values()})
    elif which=='keyboard':
        choices='ABC ERT WER WAS TRE RTZ TZU QWE UIO ZUI ASD SDF DFG FGH GHJ HJK JKL YXC XCV CVB VBN BNM MNL NML LKJ JHG HGF GFD FDS DSA OIU IUZ UZT ZTR REW EWQ YXA QAY WSX EDC RFV TGB ZHN UJM IJN IKL MKO NHZ BGT VFR CDE OPQ DEF XYZ SIM KLO GUT SEE SAU SPE HNM KFK WUK BOI AFF OFF RWD PIK UHF BER KFU IDA'.split()
    else:choices=which.split(',')
    out=tuple(dict.fromkeys(x for x in choices if all(p!=c for p,c in zip(x,ind.split()[1]))))
    assert all(len(x)==3 and set(x)<=set(ABC) for x in out)
    return out
@functools.lru_cache(64)
def rings(banned,unique):
    valid=np.zeros(676,'u4')
    alphabet=[i for i in range(26) if ABC[-i] not in banned]
    for l,m,r in product(alphabet,repeat=3):
        if unique and len({l,m,r})!=3:continue
        valid[26*l+m]|=1<<r
    return valid
@functools.lru_cache(120)
def windows(w,n,g,choices):
    s=np.array([num(x) for x in choices],dtype='i4');nt=len(s)
    disp=np.empty((nt,n+3,3),'u1')
    disp[:,:3,:]=np.array(list(path(w,'AAA',g,3)))
    z=s.copy()
    for j in range(n):
        inc=z[:,1]==NOTCH[w[1]]
        z[:,1]+=inc|(z[:,2]==NOTCH[w[2]]);z[:,0]+=inc;z[:,2]+=1;z%=26
        disp[:,3+j,:]=z
    freeze=np.array([index(w,'AAA',x,n) for x in choices],dtype='i4')
    return disp,freeze
def menus(ct,ind,choices,crib):
    g,c=ind.split()
    assert len(crib)==len(ct) and len(ct)+3<256
    if any(x==y and x in ABC for x,y in zip(ct,crib)):return
    e=3+sum(a in ABC and b in ABC for a,b in zip(crib,ct))
    edges=np.zeros((len(choices),e,3),'u1');order=np.zeros((len(choices),27),'u1');loops=np.zeros((len(choices),e+1),'u1')
    for j,q in enumerate(choices):
        compiled=compile_menu(c+ct,q+crib,0)
        if compiled is None:continue
        ed,ord,loop=compiled
        edges[j]=ed;order[j,0]=len(ord);order[j,1:1+len(ord)]=ord
        loops[j,0]=len(loop);loops[j,1:1+len(loop)]=loop
    return edges,order,loops
def setting(idx,choices):
    k,x=divmod(int(idx),17576)
    return choices[k],letters([-int(x//676),-int(x//26%26),-int(x%26)])
def project(arr,base):
    d=arr['id'];k=d//17576;s=base[k]
    return (s//17576*17576+((d//676+s//676)%26)*676+((d//26+s//26)%26)*26+(s+d)%26).astype('i4')
def one(w,ref,n,g,choices,allowed,menu,cap):
    scr=expanded(w,ref);disp,base=windows(w,n,g,choices);edges,order,loops=menu
    out=np.empty(cap,hitdt)
    k=api(scr.ctypes.data,disp.ctypes.data,n+3,len(choices),allowed.ctypes.data,edges.ctypes.data,edges.shape[1],
        order.ctypes.data,loops.ctypes.data,out.ctypes.data,cap)
    if k>cap:raise OverflowError((w,k,cap))
    return out[:k].copy()
def test():
    rng=np.random.default_rng(202606)
    d=json.loads((ROOT/'data/controls.json').read_text())
    ncheck=0
    for lab,m in d.items():
        if m['derived']!=m['st'] or len(m['ct'])>220:continue
        w=m['w'];ct=m['ct'];n=len(ct);g,c=m['ind'].split()
        choices=tuple(sorted(set([m['st']]+[q for q in proposed('keyboard',m['ind'])[:6]])))
        x=int(rng.integers(0,n-14));crib='.'*x+m['pt'][x:x+14]+'.'*(n-x-14)
        if sum(v in ABC for v in crib)<11:continue
        menu=menus(ct,m['ind'],choices,crib)
        cand=one(w,'B',n,g,choices,rings('',False),menu,30000)
        base=windows(w,n,g,choices)[1];ids=project(cand,base)
        ok=False
        for a,i in zip(cand,ids):
            start,ring=setting(a['id'],choices)
            assert i==index(w,ring,start,n)
            if (start,ring)==(m['st'],m['ring']) and plugs(board(m['plug'])) in boards(a['p'],10-int(a['pairs'])):ok=True
        assert ok,(lab,m['plug'],len(cand),choices)
        ncheck+=1
    print(ncheck,'published-key controls with intact indicators passed')
    count=0
    for _ in range(160):
        n=int(rng.integers(18,90));w=random.Random(n).choice(ORDERS)
        g=letters(rng.integers(26,size=3));start=letters(rng.integers(26,size=3))
        ref='BC'[n%2];p=plugs(board(letters(rng.permutation(26)[:20])))
        ring=letters(rng.permutation(26)[:3]);ind=g+' '+crypt(w,ring,g,p,start,ref)
        ct=letters(rng.integers(26,size=n));pt=crypt(w,ring,start,p,ct,ref)
        choices=(start,)+proposed('keyboard',ind)[:8]
        x=int(rng.integers(n-11));crib='.'*x+pt[x:x+11]+'.'*(n-x-11)
        menu=menus(ct,ind,choices,crib);banned=''.join(c for c in ABC[:10] if c not in ring)
        cand=one(w,ref,n,g,choices,rings(banned,True),menu,20000)
        assert any(setting(a['id'],choices)==(start,ring) and p in boards(a['p'],10-int(a['pairs'])) for a in cand)
        for ids,b in expand(cand):
            for i,a in zip(ids,b):
                st,r=setting(i,choices);leads=plugs(a)
                assert crypt(w,r,g,leads,st,ref)==ind[-3:]
                assert crypt(w,r,st,leads,ct,ref)[x:x+11]==pt[x:x+11]
                count+=1
    print('160 random restricted ring searches passed',count,'full solutions')
def campaign(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    meta=d/'plan.json';journal=d/'journal.jsonl';m=msg(a.target);ct=m['ct'];ind=m['ind'];g=ind[:3];n=len(ct)
    choices=proposed(a.keys,ind);allowed=rings(a.banned,a.unique)
    orders=[w for w in ORDERS if all(c!=b for c,b in zip(w,a.adjacent))]
    if a.orders!='ALL':orders=[w for w in orders if w in a.orders.split(',')]
    nr=sum(int(x).bit_count() for x in allowed)
    assert nr and orders and choices
    items=a.cribs.split(',') if not a.cribs.startswith('+') else (ROOT/'data'/a.cribs[1:]).read_text().split()
    todo=[];blocked=thin=0;seen=set()
    for c in items:
        for o in range(n-len(c)+1):
            if a.at and o+1 not in a.at:continue
            if a.tail and o+len(c)<n-a.tail+1:continue
            full='.'*o+c+'.'*(n-o-len(c))
            if full in seen:continue
            seen.add(full)
            if any(x==y and x in ABC for x,y in zip(ct,full)):blocked+=1;continue
            edges=sum(x in ABC and y in ABC for x,y in zip(ct,full))
            if edges<a.minletters:thin+=1;continue
            todo.append(dict(crib=full,at=1,k=n,ct=ct,edges=edges,label=c,position=o+1))
    cfg=dict(target=a.target,ct=ct,ind=ind,ref=a.ref,keys=choices,orders=orders,unique=a.unique,
        banned=a.banned,nrings=nr,blocked=blocked,thin=thin,tasks=todo)
    if meta.exists():assert json.loads(meta.read_text())==json.loads(json.dumps(cfg))
    else:meta.write_text(json.dumps(cfg,indent=1))
    prev={json.loads(z)['job'] for z in journal.read_text().splitlines()} if journal.exists() else set()
    print(now(),len(todo),'jobs',len(prev),'completed',blocked,'blocked',thin,'thin',len(choices),'keys',len(orders),'orders',nr,'rings',len(choices)*len(orders)*nr,'cases per task',flush=True)
    if a.plan:return
    until=dt.datetime.fromisoformat(a.until).timestamp()
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for i,x in enumerate(todo):
            if i in prev:continue
            if (d/'STOP').exists() or time.time()>=until:print(now(),'pause',i);return
            t=time.time();mn=menus(ct,ind,choices,x['crib'])
            fs={w:pool.submit(one,w,a.ref,n,g,choices,allowed,mn,a.cap) for w in orders}
            hits={w:z for w,f in fs.items() if len(z:=f.result())}
            cnt=sum(map(len,hits.values()))
            if hits:
                # Keep exact anchored IDs separately. Screen by the full
                # normalized path. At least one indicator fit is guaranteed.
                raw=d/'anchored';raw.mkdir(exist_ok=True)
                np.savez(raw/f'{i:06d}.npz',**hits)
                for w,z in hits.items():z['id']=project(z,windows(w,n,g,choices)[1])
                np.savez(d/f'{i:06d}.npz',**hits)
            rec=dict(**x,job=i,count=cnt,end=now(),secs=round(time.time()-t,4))
            with journal.open('a') as f:f.write(json.dumps(rec)+'\n')
            print(now(),i,x['label'],x['position'],cnt,rec['secs'],flush=True)
    print(now(),'done',flush=True)
    if a.screen:screen(a.tag)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        p=argparse.ArgumentParser()
        p.add_argument('target');p.add_argument('tag');p.add_argument('cribs')
        p.add_argument('--keys',default='keyboard');p.add_argument('--unique',action='store_true');p.add_argument('--banned',default='')
        p.add_argument('--adjacent',default='');p.add_argument('--orders',default='ALL')
        p.add_argument('--at',type=int,nargs='+');p.add_argument('--tail',type=int,default=0)
        p.add_argument('--threads',type=int,default=5);p.add_argument('--cap',type=int,default=50000)
        p.add_argument('--plan',action='store_true');p.add_argument('--screen',action='store_true')
        p.add_argument('--ref',default='B');p.add_argument('--minletters',type=int,default=10)
        p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
        campaign(p.parse_args())

