"""Double-name bombe. Take the word length and repetition as a crib,
leaving each name letter unknown. For a reciprocal plugboard P and rotor
involutions R_i at the successive times, plaintext equality is equivalent
to P(c_j) = R_j(R_i(P(c_i))). The reverse is R_i R_j. Unlike a fixed
letter crib, a duplicated ciphertext is possible and furnishes a loop.
All other edges are conventional plaintext/ciphertext equations.

Templates have precisely two '@' positions per repeat. The same length
is used for both copies. E.g. STANDORTX@X@X (only the X's are literal
within the repetition) or VERPFLXLAGER@X@X. Supply lengths and offsets
separately. No claim about the unknown word without checking the actual
decryption and original evidence. With --omit 1 the case in which each
one of the repeated pairs fails is tried separately.
"""
from cribs import *
import bombe
api=C.CDLL(str(ROOT/'build/twins.dll')).findmenus
api.argtypes=find.argtypes;api.restype=ii
def graph(ct,mask,pairs):
    edges=[];adj={i:[] for i in range(26)}
    def edge(a,b,i,j):
        t=len(edges)*2
        adj[a].append((b,t));adj[b].append((a,t+1))
        edges.append((a,b,i,j))
    assert len(ct)==len(mask) and len(ct)<256
    for i,(p,c) in enumerate(zip(mask,ct)):
        if p in '-.?' or c=='-':continue
        if p==c:return
        edge(*num(p+c),i,255)
    for i,j in pairs:
        if ct[i]!='-' and ct[j]!='-':edge(*num(ct[i]+ct[j]),i,j)
    order=sorted((a for a in adj if adj[a]),key=lambda v:-len(adj[v]))
    if not order:return
    cycles=[]
    for root in order:
        if len(adj[root])<2:continue
        for y,k in adj[root]:
            q=deque([(y,[k])]);seen={y}
            while q:
                z,sofar=q.popleft()
                if z==root:
                    cost=sum(1+(edges[t//2][3]!=255) for t in sofar)
                    cycles.append((cost,-len(adj[root]),root,sofar));break
                for nxt,ix in adj[z]:
                    if ix//2==k//2 or nxt in seen:continue
                    q.append((nxt,sofar+[ix]));seen.add(nxt)
    loop=[]
    if cycles:
        _,_,root,loop=min(cycles)
        order.remove(root);order.insert(0,root)
    return tuple(np.array(v,dtype='u1') for v in (edges,order,loop))

def one(w,ref,n,menu,cap,lo=0,hi=None):
    ed,order,loop=menu
    st=schedules(n)[0];scr=expanded(w,ref)
    out=np.empty(cap,hitdt)
    k=api(scr.ctypes.data,st.ctypes.data,n,lo,len(st) if hi is None else hi,
        ed.ctypes.data,len(ed),order.ctypes.data,len(order),loop.ctypes.data,len(loop),out.ctypes.data,cap)
    if k>cap:raise OverflowError((w,cap))
    return out[:k].copy()
def mask_pair(template,k):
    a,b,c=template.split('@')
    i=len(a);j=i+k+len(b)
    return a+'.'*k+b+'.'*k+c,[(i+s,j+s) for s in range(k)]
def tasks(a,ct):
    skipped=blocked=0;todo=[];seen=set()
    for pat in a.templates.split(','):
        for k in a.lengths:
            mask,pairs=mask_pair(pat,k);n=len(mask)
            if n>len(ct):continue
            for o in range(len(ct)-n+1):
                if a.at and o+1 not in a.at:continue
                if a.tail and o+n<len(ct)-a.tail+1:continue
                sub=ct[o:o+n]
                possible=[pair for pair in pairs if '-' not in (sub[pair[0]],sub[pair[1]])]
                for keep in itertools.combinations(possible,max(0,len(possible)-a.omit)):
                    key=(o,mask,keep)
                    if key in seen:continue
                    seen.add(key)
                    menu=graph(sub,mask,keep)
                    if menu is None:blocked+=1;continue
                    ed,order,loop=menu
                    if len(ed)<a.minletters:skipped+=1;continue
                    todo.append(dict(crib=mask,at=o+1,k=n,ct=sub,edges=len(ed),loop=len(loop),
                        template=pat,size=k,pairs=[list(x) for x in keep]))
    return todo,blocked,skipped
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True)
    meta=d/'plan.json';jour=d/'journal.jsonl';m=msg(a.target);ct=m['ct']
    todo,blocked,thin=tasks(a,ct)
    if a.cycles:todo.sort(key=lambda x:(x['loop']==0,x['loop'],-x['edges']))
    cfg=dict(target=a.target,ref=a.ref,ct=ct,ind=m['ind'],tasks=todo,blocked=blocked,thin=thin,orders=a.orders)
    if meta.exists():assert json.loads(meta.read_text())==cfg
    else:meta.write_text(json.dumps(cfg,indent=1))
    orders=ORDERS if a.orders=='ALL' else a.orders.split(',')
    prev={json.loads(x)['job'] for x in jour.read_text().splitlines()} if jour.exists() else set()
    end=dt.datetime.fromisoformat(a.until).timestamp()
    print(now(),len(todo),'menus',len(prev),'finished',blocked,'blocked',thin,'thin',flush=True)
    if a.plan:return
    with cf.ThreadPoolExecutor(a.threads) as pool:
        for i,x in enumerate(todo):
            if i in prev:continue
            if time.time()>=end or (d/'STOP').exists():print(now(),'paused',i);return
            t=time.time()
            menu=graph(x['ct'],x['crib'],x['pairs'])
            fs={w:pool.submit(one,w,a.ref,x['k'],menu,a.cap) for w in orders}
            r={w:v for w,f in fs.items() if len(v:=f.result())}
            count=sum(map(len,r.values()))
            if r:np.savez(d/f'{i:06d}.npz',**r)
            rec=dict(**x,job=i,count=count,secs=round(time.time()-t,3),end=now())
            with jour.open('a') as f:f.write(json.dumps(rec)+'\n')
            print(now(),i,x['template'],x['size'],x['at'],'edges',x['edges'],'loop',x['loop'],'partial',count,rec['secs'],flush=True)
        print(now(),'done',flush=True)
    if a.screen:screen(a.tag)
def test():
    rng=np.random.default_rng(2061)
    for lab,temp,k in [('ANERF','NEUERGEFEQTSTANDX@X@',7),('ZNLZT','VERPFLXLAGER@X@X',6),('HOEPG','INX@X@XHOCKX',8)]:
        m=msg(lab);ct=m['ct'];pt=m['pt'];mask,pairs=mask_pair(temp,k)
        o=pt.index(mask.split('.')[0]);sub=ct[o:o+len(mask)];w=m['w']
        menu=graph(sub,mask,pairs)
        hits=one(w,'B',len(sub),menu,80000)
        bk=index(w,m['ring'],m['st'],len(ct));p=board(m['plug'])
        ok=False
        for ids,bs in expand(hits):
            for i,a in lift(ids,len(ct),len(sub),o):
                ok=ok or bool(((a==bk)&(bs[i]==p).all(1)).any())
        print(lab,o,temp,len(hits),ok,flush=True)
        assert ok
    stats=collections.Counter()
    for j in range(150):
        k=int(rng.integers(5,12));m=int(rng.integers(8,14))
        n=m+k*2
        w=str(rng.choice(ORDERS));st=letters(rng.integers(26,size=3));ring=letters(rng.integers(26,size=3))
        plug=plugs(board(letters(rng.permutation(26)[:20])))
        prefix=letters(rng.integers(26,size=m))
        body=letters(rng.integers(26,size=k))
        pt=prefix+body*2;ct=crypt(w,ring,st,plug,pt)
        ix=index(w,ring,st,n);h=ix//17576
        mask,pairs=mask_pair(prefix+'@@',k)
        menu=graph(ct,mask,pairs);stats[len(menu[2])]+=1
        hits=one(w,'B',n,menu,40000,h,h+1)
        assert any(a['id']==ix and plug in boards(a['p'],10-int(a['pairs'])) for a in hits)
        for ids,bs in expand(hits):
            text=decipher(w,ct,ids,bs)
            assert (text[:,:m]==num(prefix)).all() and (text[:,m:m+k]==text[:,m+k:]).all()
        if j%5==0:
            a=one(w,'B',n,graph(ct,pt,[]),40000,h,h+1)
            b=enumerate_w(w,'B',n,h,h+1,compile_menu(ct,pt,0))
            assert sorted(map(bytes,a))==sorted(map(bytes,b))
    print('150 random examples passed, loop lengths including trees',stats)
if __name__=='__main__':
    import itertools
    if sys.argv[1]=='test':test()
    else:
        p=argparse.ArgumentParser()
        p.add_argument('target');p.add_argument('tag');p.add_argument('templates')
        p.add_argument('--lengths',type=int,nargs='+',default=list(range(5,13)))
        p.add_argument('--at',type=int,nargs='+');p.add_argument('--tail',type=int,default=0)
        p.add_argument('--omit',type=int,default=0);p.add_argument('--orders',default='ALL')
        p.add_argument('--minletters',type=int,default=13);p.add_argument('--threads',type=int,default=8)
        p.add_argument('--cycles',action='store_true');p.add_argument('--screen',action='store_true')
        p.add_argument('--ref',default='B');p.add_argument('--cap',type=int,default=80000)
        p.add_argument('--until',default='2026-12-19T00:18:15+00:00');p.add_argument('--plan',action='store_true')
        main(p.parse_args())

