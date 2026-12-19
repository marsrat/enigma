"""Resolve every physical realization of a specified exact local menu.
Score the remaining letters independently of the forced positions.
"""
from rank import *
import cribs,sys
from search import now
def one(d,cfg,i,models):
    t=cfg['tasks'][i];o=t['at']-1;k=t['k'];ct=cfg['ct'];n=len(ct);ref=cfg['ref']
    assert all(a in ABC for a in t['crib']) and all(a in ABC for a in ct[o:o+k])
    combos=partial=passed=0;entries=[];grid=collections.Counter();left=set()
    with np.load(d/f'{i:06d}.npz') as z:
        for w in z.files:
            partial+=len(z[w])
            for a,b in cribs.expand(z[w]):
                for ix,ids in cribs.lift(a,n,k,o):
                    boards=b[ix];combos+=len(ids)
                    info=testind(w,n,ids,boards,cfg['ind'],ref)
                    valid=info[:,0]>0;passed+=int(valid.sum())
                    if not valid.any():continue
                    raw=decipher(w,ct,ids[valid],boards[valid],ref)
                    masked=raw.copy();masked[:,o:o+k]=26
                    scores=rank_matrix(features(masked),info[valid])['language']
                    for (row,h,pt,j,score) in zip(boards[valid],info[valid],raw,ids[valid],scores):
                        p=plugs(row);s=strpt(pt)
                        assert s[o:o+k]==t['crib']
                        fits=recover(w,int(j),p,n,cfg['ind'],ref)
                        assert len(fits)==h[0]
                        for ring,start,_ in fits:
                            g,e=cfg['ind'].split()
                            assert crypt(w,ring,g,p,e,ref)==start
                            assert crypt(w,ring,start,p,s,ref)==ct
                            assert index(w,ring,start,n)==int(j)
                            key=(w,ring,start,p)
                            if key in left:continue
                            left.add(key);present=[]
                            for name,m in models.items():
                                if start not in m['choices']:continue
                                if m.get('unique') and len(set(ring))<3:continue
                                if set(ring)&set(m.get('banned') or ''):continue
                                if m.get('adjacent') and any(x==y for x,y in zip(w,m['adjacent'])):continue
                                assert m['ref']==ref
                                grid[name]+=1;present.append(name)
                            entries.append(dict(order=w,ring=ring,start=start,plug=p,raw=s,residual=round(float(score),4),within=present))
    entries.sort(key=lambda a:-a['residual'])
    for j,v in enumerate(entries,1):
        v['rank']=j
        if j<=5 or v['within']:
            assert external(v['order'],v['ring'],cfg['ind'][:3],v['plug'],cfg['ind'][4:],ref)==v['start']
            assert external(v['order'],v['ring'],v['start'],v['plug'],v['raw'],ref)==ct
    result=dict(crib=t['crib'],start_at=t['at'],partial=partial,full=combos,indicator_paths=passed,
                realizations=len(entries),in_grid={name:grid[name] for name in models})
    print(now(),result,flush=True)
    for x in entries[:2]:print(x,flush=True)
    result.update(top=entries[:10],within=[v for v in entries if v['within']])
    fn=d/('aliases-'+str(i)+'.jsonl')
    fn.write_text(''.join(json.dumps(v)+'\n' for v in entries))
    return result
def run(tag,names):
    d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text())
    models={k:json.loads((d.parent/k/'settings.json').read_text()) for k in names}
    for m in models.values():
        assert m['target']==cfg['target'] and m['orders']=='ALL' and m['ct']==cfg['ct']
    summary=dict(target=cfg['target'],verified_solution=False,findings=[one(d,cfg,i,models) for i in range(len(cfg['tasks']))])
    (d/'alignment.json').write_text(json.dumps(summary,indent=1))
if __name__=='__main__':run(sys.argv[1],sys.argv[2:])
