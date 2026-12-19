"""Crib menus with repeated letter loops and exact plugboard propagation.
All positions are zero-based on the body (no identifying group).
The hit count is for partial boards, whose completions may number >1.
"""
from paths import *
import ctypes as C, sys,time,datetime as dt, concurrent.futures as cf
from collections import deque
lib=C.CDLL(str(ROOT/'build/menu2.dll'))
vp=C.c_void_p;ii=C.c_int
find=lib.findmenus
find.argtypes=[vp,vp,ii,ii,ii,vp,ii,vp,ii,vp,ii,vp,ii]
find.restype=ii
hitdt=np.dtype([('id','<i4'),('p','u1',26),('left','u1'),('pairs','u1')])
@functools.lru_cache(maxsize=60)
def expanded(w,ref):
    a=scrambler(w,ref).reshape(676,26,26)
    b=np.zeros((676,52,32),'u1')
    b[:,:26,:26]=a;b[:,26:,:26]=a
    return b
def compile_menu(ct,pt,off):
    assert 0<=off and off+len(pt)<=len(ct) and len(ct)<256
    edges=[];adj={i:[] for i in range(26)}
    for i,p in enumerate(pt,off):
        if p in '.-?' or ct[i]=='-':continue
        a,b=num(p+ct[i])
        if a==b:return None
        k=len(edges);edges.append((a,b,i))
        adj[a].append((b,k));adj[b].append((a,k))
    assert edges
    order=sorted((a for a in adj if adj[a]),key=lambda v:-len(adj[v]))
    cycles=[]
    for root in order:
        if len(adj[root])<2:continue
        for y,k in adj[root]:
            q=deque([(y,[k])]);seen={y}
            while q:
                z,sofar=q.popleft()
                if z==root:
                    cycles.append((len(sofar),-len(adj[root]),root,sofar));break
                for nxt,ix in adj[z]:
                    if ix==k or nxt in seen:continue
                    q.append((nxt,sofar+[ix]));seen.add(nxt)
    loop=[]
    if cycles:
        _,_,root,loop=min(cycles)
        order.remove(root);order.insert(0,root)
    return tuple(np.array(v,dtype='u1') for v in (edges,order,loop))
def enumerate_w(w,ref,n,lo,hi,menu,cap=100000):
    scr=expanded(w,ref);st=schedules(n)[0]
    ed,order,loop=menu
    out=np.empty(cap,hitdt)
    count=find(scr.ctypes.data,st.ctypes.data,n,lo,hi,ed.ctypes.data,len(ed),
        order.ctypes.data,len(order),loop.ctypes.data,len(loop),out.ctypes.data,cap)
    if count>cap:raise OverflowError((w,lo,hi,cap))
    return out[:count].copy()
def boards(p,left):
    b=list(map(int,p));un=[i for i,a in enumerate(b) if a==255]
    for i in un:b[i]=i
    def rec(rem,need):
        if not need:yield plugs(b);return
        if len(rem)>2*need:yield from rec(rem[1:],need)
        x=rem[0]
        for j,y in enumerate(rem[1:],1):
            b[x]=y;b[y]=x
            yield from rec(rem[1:j]+rem[j+1:],need-1)
            b[x]=x;b[y]=y
    yield from rec(un,left)
def run(ct,crib,offset,ref='B',orders=ORDERS,workers=10,span=None,cap=40000):
    menu=compile_menu(ct,crib,offset)
    if menu is None:return None
    n=len(ct);st=schedules(n)[0]
    lo,hi=span or (0,len(st))
    with cf.ThreadPoolExecutor(workers) as pool:
        fs={w:pool.submit(enumerate_w,w,ref,n,lo,hi,menu,cap) for w in orders}
        return {w:r for w,f in fs.items() if len(r:=f.result())}
def test():
    m=messages()['JBIYH'];ct=m['ct'];w='541';start='TZU';ring='EXT'
    plug='AU BI CY ET FL HK MP NR OX QV'
    id=index(w,ring,start,len(ct));pt=crypt(w,ring,start,plug,ct)
    for offset,k in [(0,17),(12,22),(26,18),(38,17)]:
        r=run(ct,pt[offset:offset+k],offset,orders=[w],span=(id//17576,id//17576+1))
        hit=next(a for a in r[w] if a['id']==id)
        assert plug in boards(hit['p'],10-hit['pairs'])
        print('control',offset,k,len(r[w]),hit['pairs'],flush=True)
    rng=np.random.default_rng(900)
    for _ in range(50):
        n=20
        ct=letters(rng.integers(26,size=n))
        w=rng.choice(ORDERS);st=letters(rng.integers(26,size=3));ring=letters(rng.integers(26,size=3))
        plug=plugs(board(letters(rng.permutation(26)[:20])))
        id=index(w,ring,st,n)
        pt=crypt(w,ring,st,plug,ct)
        result=run(ct,pt,0,orders=[w],span=(id//17576,id//17576+1))
        hit=next(a for a in result[w] if a['id']==id)
        assert plug in boards(hit['p'],10-int(hit['pairs']))
    print('50 random full menus passed.')
def scan(k,crib,offset,ref='B',orders=ORDERS,workers=10):
    t=time.time();m=messages()[k];ct=m['ct']
    r=run(ct,crib,offset,ref,orders,workers)
    if r is None:print(k,offset,crib,'self-conflict');return
    raw=sum(map(len,r.values()))
    print(dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'),k,ref,offset,crib,len(orders),'orders',round(time.time()-t,3),'s',raw,'partial boards',flush=True)
    if raw>250:
        np.savez(ROOT/'results'/f'{k}_{ref}_{offset}_{crib}.npz',**r)
        return
    nc=valid=0
    for w,arr in r.items():
        for h in arr:
            id=int(h['id'])
            for p in boards(h['p'],10-int(h['pairs'])):
                nc+=1
                for rings,start,err in recover(w,id,p,len(ct),m['ind'],ref):
                    valid+=1
                    pt=crypt(w,rings,start,p,ct,ref)
                    assert all(a==b or a in '.-?' or b=='-' for a,b in zip(crib,pt[offset:]))
                    print(w,rings,start,p,pt,flush=True)
    print(nc,'complete boards',valid,'exact indicator fits',flush=True)
if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:scan(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 0)

