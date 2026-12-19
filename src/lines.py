"""Operator habit hypotheses on the physical Enigma I keyboard.
Enumerate every three equally spaced, collinear key center, in both
directions, and three-letter consecutive alphabetic runs. Keep nonlocal
diagonals such as the one made by the clear RGN and the solved RHL.
An argument to jsearch.py is a comma-separated list of message starts.
No inferred habits are treated as historical evidence for a decryption.
"""
from machine import *
from collections import Counter
import sys
ROWS=['QWERTZUIO','ASDFGHJK','PYXCVBNML']
POS={ch:(2*i+j%2,j) for j,row in enumerate(ROWS) for i,ch in enumerate(row)}
assert set(POS)==set(ABC) and len(POS)==26
def delta(s):
    (a,b),(c,d),(e,f)=(POS[t] for t in s)
    if (a,b)==(c,d) or (c-a,d-b)!=(e-c,f-d):return None
    return c-a,d-b
def shape(s):
    d=delta(s)
    return ('slope' if abs(d[1]) else 'row')+str(abs(d[0])) if d else None
def generate():
    found={}
    for w in map(''.join,permutations(ABC,3)):
        ch=shape(w)
        if ch:found[w]=ch
        elif w in ABC or w[::-1] in ABC:found[w]='alphabet'
    # Check a geometric enumeration that constructs the third point
    # directly instead of classifying full triples.
    bypos=dict((v,k) for k,v in POS.items());check=set()
    for a,(x,y) in POS.items():
        for b,(u,v) in POS.items():
            pos=2*u-x,2*v-y
            if a!=b and pos in bypos:check.add(a+b+bypos[pos])
    assert check=={s for s,x in found.items() if x!='alphabet'}
    assert shape('RGN')=='slope3' and shape('RHL')=='slope5' and shape('QAY')=='slope1'
    return found
def catalog():
    f=generate()
    solved=json.loads((ROOT/'data/controls.json').read_text())
    out=dict(layout=ROWS,classes=f,controls={},targets={})
    for w,x in solved.items():
        a=x['ind'][:3];b=x['st']
        out['controls'][w]=dict(clear=a,key=b,clear_class=f.get(a),key_class=f.get(b),header_exact=x['derived']==b)
    for tag,t in [('k3','KLJBO'),('ej1','EHSTQ'),('rj1','RXPSB'),(None,'LXACA')]:
        m=messages()[t];g,c=m['ind'].split()
        old=json.loads((ROOT/'results'/tag/'settings.json').read_text())['choices'] if tag else []
        assert all(all(x!=y for x,y in zip(z,c)) for z in old)
        good={z:k for z,k in f.items() if all(x!=y for x,y in zip(z,c))}
        prior=[z for z in good if z in old]
        other=[z for z in good if z not in old]
        other.sort(key=lambda v:([f.get(g),'slope1','row2','slope3','slope5','alphabet','row4','slope7','row6','row8'].index(f[v]),v))
        out['targets'][t]=dict(ind=m['ind'],source=tag,legal=len(good),tested=prior,extra=other,classes=dict(Counter(good[z] for z in other)))
        assert set(good)==set(other)|set(prior) and set(other).isdisjoint(prior)
    return out
if __name__=='__main__':
    a=catalog()
    if len(sys.argv)>1:print(','.join(a['targets'][sys.argv[1]]['extra']))
    else:
        (ROOT/'data/lines.json').write_text(json.dumps(a,indent=1))
        print('Complete straight lines and adjacent alphabetic triplets',len(a['classes']),Counter(a['classes'].values()))
        print('Controls',len(a['controls']),Counter(q['key_class'] for q in a['controls'].values()))
        for k,v in a['targets'].items():print(k,v['ind'],v['legal'],len(v['tested']),len(v['extra']),v['classes'])

