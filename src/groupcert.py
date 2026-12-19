"""Check the long-crib coverage proof and the actual saved mask sequence.
On test, plant two forced substitutions and seven ordinary substitutions
in the first 52 letters of a solved message. Pass the original ciphertext
to the solver to verify recovery at the edge of the promised coverage.
"""
from groupcover import *
import itertools,collections,math
def check(ct,fam,tasks):
    off=fam['at']-1;h=fam['guess'];s=ct[off:off+len(h)];k=fam['k'];p=fam['partition']
    mandatory={j for j,(x,y) in enumerate(zip(h,s)) if x==y and x in ABC}
    selectable={j for j,(x,y) in enumerate(zip(h,s)) if x!=y and x in ABC and y in ABC}
    assert sorted(selectable)==sorted(itertools.chain(*p))
    assert len(mandatory)==fam['clash'] and fam['max_total']==len(mandatory)+len(p)-k
    assert math.comb(len(selectable),len(p)-k)==fam['covered_maximal']
    needed=set(itertools.combinations(range(len(p)),k))
    assert len(needed)==fam['menus']
    for m in tasks:
        assert m['ct']==s and m['known']==len(mandatory)+len(selectable)
        assert m['needed']==m['known']-fam['max_total']
        pick=tuple(m['groups']);needed.remove(pick)
        good={j for i in pick for j in p[i]}
        assert m['edges']==len(good)
        assert m['crib']==''.join(c if i in good else '.' for i,c in enumerate(h))
    return len(needed)
def tests():
    m=json.loads((ROOT/'data/controls.json').read_text())['JBIYH']
    ct=m['ct'][:52];pt=m['pt'][:52];hyp=list(pt)
    for j in [0,2]:hyp[j]=ct[j]
    for j in [7,12,18,22,31,45,50]:hyp[j]=next(c for c in ABC if c not in (pt[j],ct[j]))
    assert sum(x!=y for x,y in zip(hyp,pt))==9
    tasks,fam=grouped(ct,['1 10 3 '+''.join(hyp)],22061725,None,14)
    assert check(ct,fam[0],tasks)==0
    masks=[x for x in tasks if all(a=='.' or a==b for a,b in zip(x['crib'],pt))]
    assert masks and len(tasks)==120
    w=m['w'];ring=m['ring'];st=m['st'];p=m['plug'];g,e=m['ind'].split()
    x=masks[0];target=index(w,ring,st,52)
    sets=run(ct,x['crib'],0,'B',[w],2,cap=100000)
    filt,_,_=filter_hits(sets,ct,''.join(hyp),'B',9)
    hit=filt[w]
    assert any((r['id']==target and list(r['p'])==board(p)) for r in hit)
    assert external(w,ring,st,p,pt)==ct and external(w,ring,g,p,st)==e
    print('JBIYH with 9 differences, 2 forced,',len(masks),'intact masks, recovered exact known path and board.')
def audit(t):
    d=ROOT/'results'/t;cfg=json.loads((d/'plan.json').read_text())
    assert cfg['tries']=='partition-v1'
    active={};data=[json.loads(r) for r in (d/'journal.jsonl').read_text().splitlines()]
    for rec in data:
        i=rec['job'];assert i not in active
        assert all(rec[k]==v for k,v in cfg['tasks'][i].items())
        active[i]=rec
    result={'tag':t,'orders':cfg['orders'],'ref':cfg['ref'],'jobs':len(data),'planned':len(cfg['tasks']),'families':[]}
    for f in cfg['families']:
        ids=[i for i,m in enumerate(cfg['tasks']) if (m['at'],m['hyp'])==(f['at'],f['guess'])]
        assert not check(cfg['ct'],f,[cfg['tasks'][i] for i in ids])
        rows=[active[i] for i in ids if i in active];uncovered=check(cfg['ct'],f,rows)
        entry=dict(text=f['guess'],at=f['at'],forced=f['clash'],max_errors=f['max_total'],maximal_sets=f['covered_maximal'],
                   completed_masks=len(rows),missing_masks=uncovered,coverage_certified=uncovered==0,
                   body_matches=sum(r['count'] for r in rows),expanded=sum(r['expanded'] for r in rows))
        result['families'].append(entry);print(entry)
    (d/'certificate.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':
    if sys.argv[1]=='test':tests()
    else:audit(sys.argv[1])
