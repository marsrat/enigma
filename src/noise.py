"""Diagnostic for garbles in already-decrypted traffic.
The evidence file contains manual hypotheses about a selection of equal-
length substitutions in real neighboring decrypts. Targets never enter the
fit. Scores compare error channels conditional on *there being* an error.
They do not identify a key. In particular the distance diagnostic does not
authorize a change to any ciphertext or to any machine reading.
"""
from machine import *
import math,functools,collections,numpy as np
# Alphabetic letters in ITU-R M.1677-1, Annex 1.
symbols=dict(zip(ABC,'.- -... -.-. -.. . ..-. --. .... .. .--- -.- .-.. -- -. --- .--. --.- .-. ... - ..- ...- .-- -..- -.-- --..'.split()))
assert len(set(symbols.values()))==26
@functools.lru_cache(2048)
def distance(a,b):
    row=list(range(len(b)+1))
    for i,x in enumerate(a,1):
        v=[i]
        for j,y in enumerate(b,1):v.append(min(row[j]+1,v[j-1]+1,row[j-1]+(x!=y)))
        row=v
    return row[-1]
def keyboard(rows):
    coords={c:(x+(y%2)*.5,y) for y,row in enumerate(rows.split()) for x,c in enumerate(row)}
    assert set(coords)==set(ABC)
    return lambda x,y:math.dist(coords[x],coords[y])
def channel(fn):
    q=np.array([[fn(x,y) if x!=y else 0 for y in ABC] for x in ABC])
    return 25*q/q.sum(axis=1,keepdims=True)
def morse(x,y):return distance(symbols[x],symbols[y])
key=keyboard('QWERTZUIO ASDFGHJK PYXCVBNML')
def gap(x,y):return min((ABC.index(x)-ABC.index(y))%26,(ABC.index(y)-ABC.index(x))%26)
matrices={
    'uniform':channel(lambda x,y:1),
    'Morse_soft':channel(lambda x,y:math.exp(-1.15*morse(x,y))),
    'Morse_close':channel(lambda x,y:math.exp(-3.5*morse(x,y))),
    'alphabet':channel(lambda x,y:math.exp(-1.2*gap(x,y))),
    'machine_neighbor':channel(lambda x,y:math.exp(-2.2*key(x,y))),
    'plain_neighbor':channel(lambda x,y:math.exp(-2.2*key(x,y))),
    'plain_alphabet':channel(lambda x,y:math.exp(-1.2*gap(x,y))),
    'similar_shapes':channel(lambda x,y:1+22*any(x in z and y in z for z in 'UV UN MN AU AE CG GQ HN IU IJ IV IN IR ER EN EV LV JL ZR FJ KS XK TW VW TV HG BD DH BH PL DT OT LZ OQ'.split()))
}
assert all(np.allclose(mat.sum(1),25) for mat in matrices.values())
def row(x,y,u,v):
    # Expected/observed ciphertext and proposed/actual raw plaintext.
    assert x!=y and u!=v and x!=u and y!=v,(x,y,u,v)
    pair=num(x+y);plain=num(u+v)
    return [m[tuple(plain if k.startswith('plain') else pair)] for k,m in matrices.items()]
def facts():
    controls=json.loads((ROOT/'data/controls.json').read_text());examples=[];n=0;used=set()
    for l in (ROOT/'data/noise-pairs.txt').read_text().splitlines():
        if l.startswith('#') or not l:continue
        k,a,b=l.split();m=controls[k];o=m['pt'].index(a)
        assert m['pt'].count(a)==1 and len(a)==len(b)
        # Limit comparison to exactly aligned known letters.
        ct=m['ct'];p=m['pt'];w=m['w'];r=m['ring'];s=m['st'];plug=m['plug']
        assert len(ct)==len(p) and crypt(w,r,s,plug,ct)==p,k
        guess=p[:o]+''.join(x if y=='.' else y for x,y in zip(a,b))+p[o+len(a):]
        required=external(w,r,s,plug,guess)
        for i,(u,v) in enumerate(zip(b,a),o):
            if u=='.' or v=='-':continue
            assert (k,i) not in used;used.add((k,i));n+=1
            if u==v:continue
            x=required[i];y=ct[i]
            examples.append(dict(k=k,pos=i+1,guess=u,raw=v,required=x,observed=y,
                morse_steps=morse(x,y),plain_near=key(u,v)<1.3,ct_near=key(x,y)<1.3))
    return n,examples
def fit(x):
    # Symmetric weak regularization. All matrices normalized relative
    # to the 25 possible wrong choices under a uniform reference model.
    p=np.ones(x.shape[1])/x.shape[1]
    for _ in range(240):
        h=x*p;a=(h/h.sum(1,keepdims=True)).sum(0)+.6;a/=a.sum()
        if np.linalg.norm(p-a)<1e-9:break
        p=a
    return p
def evaluate():
    n,z=facts();ids=np.array([v['k'] for v in z]);x=np.array([row(v['required'],v['observed'],v['guess'],v['raw']) for v in z])
    weight=fit(x);held=np.zeros(len(x));folds={}
    for label in sorted(set(ids)):
        mask=ids==label
        held[mask]=np.log(x[mask]@fit(x[~mask]))
        folds[label]=dict(errors=int(mask.sum()),score=round(float(held[mask].sum()),4))
    baseline=sum(morse(a,b)==1 for a in ABC for b in ABC if a!=b)/650
    rec=dict(letters=n,errors=len(z),messages=len(folds),one_edit=sum(v['morse_steps']==1 for v in z),
        uniform_one_edit=baseline,weights=dict(zip(matrices,weight.tolist())),held_log_gain=float(held.sum()),
        held_mean_gain=float(held.mean()),positive_folds=sum(v['score']>0 for v in folds.values()))
    print(rec,flush=True)
    return weight,dict(summary=rec,folds=folds,examples=z)
def score(w,r,st,p,ct,phrase,weight,ref='B',eps=.15):
    weight=np.asarray(weight)
    raw=crypt(w,r,st,p,ct,ref);assert len(phrase)==len(ct)
    intended=''.join(x if x in ABC and y!='-' else y for x,y in zip(phrase,raw))
    guessct=crypt(w,r,st,p,intended,ref);extra=0;errors=[];matches=0
    for i,(u,v,x,y) in enumerate(zip(phrase,raw,guessct,ct),1):
        if u not in ABC or v=='-':continue
        if u==v:matches+=1;continue
        q=math.log(float(weight@row(x,y,u,v)));extra+=q
        errors.append([i,u,v,x,y,morse(x,y),round(q,3)])
    out=dict(raw=raw,correct=matches,wrong=len(errors),log_gain=round(extra,4),edits=errors,
        conditional_score=round(matches*math.log(26*(1-eps))+len(errors)*math.log(26*eps/25)+extra,4))
    return out
def lx(tags,weight):
    for tag in tags:
        d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text());ct=cfg['ct']
        checks=[]
        if 'hypotheses' in cfg:
            hits={tuple(h.values()):h for ln in (d/'journal.jsonl').read_text().splitlines() for h in json.loads(ln)['hits']}
            for h in hits.values():
                for j,q in enumerate(cfg['hypotheses']):
                    phrase=q['full']
                    if sum(u in ABC and u!=v for u,v in zip(phrase,h['raw']))>q['t']:continue
                    checks.append((h['order'],h['ring'],h['start'],h['board'],phrase))
        else:
            for v in json.loads((d/'audit.json').read_text())['candidates']:
                checks.append((v['w'],v['ring'],v['start'],v['plugs'],v['guess']))
        rows=[]
        for w,ring,st,p,phrase in checks:
            z=score(w,ring,st,p,ct,phrase,weight)
            rows.append(dict(**z,guess=phrase,order=w,ring=ring,start=st,plugs=p))
        unique=set();top=[]
        for v in sorted(rows,key=lambda x:-x['conditional_score']):
            if (v['guess'],v['raw']) in unique:continue
            unique.add((v['guess'],v['raw']));top.append(v)
        print(tag,len(checks),'hypothesis matches',len(top),'distinct phrase / reading pairs')
        for row in top[:8]:print(row['guess'],row['raw'],row['log_gain'],row['order'],row['ring'],row['start'],row['edits'])
        (d/'noise.json').write_text(json.dumps(dict(matches=len(checks),unique=len(top),ranked=top[:500]),indent=1))
if __name__=='__main__':
    import sys
    out=ROOT/'results/noise';out.mkdir(exist_ok=True)
    weight,report=evaluate()
    (out/'channels.json').write_text(json.dumps(report,indent=1))
    lx(sys.argv[1:],weight)
