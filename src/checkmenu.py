"""Check optimized acyclic menus against the original scalar tree.
Compile menu.c -DLEGACY to build/menu.dll or retain the first build.
"""
import bombe as b
from bombe import *
original=C.CDLL(str(ROOT/'build/menu.dll')).findmenus
updated=C.CDLL(str(ROOT/'build/menu2.dll')).findmenus
for f in [original,updated]:f.argtypes=b.find.argtypes;f.restype=ii
def compare(ct,p,w,span,limit):
    answers=[];times=[]
    for f in [original,updated]:
        b.find=f;t=time.perf_counter();hits=run(ct,p,0,orders=w,span=span,cap=limit)
        times.append(time.perf_counter()-t)
        answers.append({k:sorted(bytes(h) for h in arr) for k,arr in hits.items()})
    assert answers[0]==answers[1],(ct,p,w,span)
    return times,sum(map(len,answers[0].values()))
def test():
    rng=np.random.default_rng(2026);sall=np.zeros(2);count=0
    w='341';expanded(w,'B')
    for _ in range(130):
        while True:
            n=int(rng.integers(11,19));p=letters(rng.integers(26,size=n));ct=letters(rng.integers(26,size=n))
            menu=compile_menu(ct,p,0)
            if menu is not None and not len(menu[2]):break
        st=int(rng.integers(len(schedules(n)[0])))
        times,k=compare(ct,p,[w],(st,st+1),50000)
        sall+=times;count+=k
    print('130 random forests,',count,'identical partial boards, time',sall,flush=True)
    d=ROOT/'results/r-geo1';j=json.loads((d/'plan.json').read_text())['tasks']
    for i in [415,418,421,434,449,476,120]:
        x=j[i];ts,k=compare(x['ct'],x['crib'],ORDERS[:5],None,40000)
        print(i,x['crib'],x['loop'],k,ts,flush=True)
if __name__=='__main__':test()
