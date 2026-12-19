"""KLJBO, the evening-report lead. Keep observations and reconstructions separate.
Use after k-abend and again after k-abend6. No assertions of authentication.
"""
from rank import *
import cribs,replay,peer,lines,sys,itertools,math,hashlib
from search import now
W='142';PL='BZ CH EW GT IY JO LX MQ PU RV'
M=messages()['KLJBO'];CT=M['ct'];IND=M['ind']
TERM='WOBLEIBTABENDMELDUNGFRAGEROEMFUEN'
OUT=ROOT/'results/abend'
def groups(s):return ' '.join(s[j:j+5] for j in range(0,len(s),5))
def local(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text())
    assert cfg['ct']==CT and cfg['orders']=='ALL' and cfg['ref']=='B'
    tasks=cfg['tasks'];journal=[json.loads(r) for r in (d/'journal.jsonl').read_text().splitlines()]
    assert {v['job'] for v in journal}==set(range(len(tasks)))
    assert all(v['hyp'].startswith(TERM) and v['at']==1 for v in tasks)
    masks=[sum(1<<j for j,y in enumerate(t['crib']) if y!='.') for t in tasks]
    radius=cfg.get('errors',tasks[0].get('errors'))
    assert all(len(t['hyp']) in [33,34] and not any(x==y for x,y in zip(t['hyp'],CT)) for t in tasks)
    assert CT[33]=='-' and len(TERM)==33
    copies=collections.Counter();raw=0
    for f in d.glob('*.npz'):
        with np.load(f) as z:
            for w in z.files:
                for h in z[w]:
                    ident=int(h['id']);p=plugs(h['p']);assert len(p.split())==10
                    raw+=1;copies[w,ident,p]+=1
    results=[];paths=0;alias=set();perpath=collections.Counter();perphys=collections.Counter();allboards=collections.Counter()
    for (w,j,p),cnt in sorted(copies.items()):
        n=tasks[0]['k'];sub=plain(w,j,p,CT[:n])
        delta=[i+1 for i,(a,b) in enumerate(zip(sub,TERM)) if a!=b]
        assert len(delta)<=radius
        bad=sum(1<<(v-1) for v in delta)
        assert sum((v&bad)==0 for v in masks)==cnt
        perpath[len(delta)]+=1;allboards[(w,p)]+=1
        details=[]
        for _,u in cribs.lift(np.array([j],'i4'),50,n,0):
            for h in u:
                paths+=1
                for r,s,_ in recover(w,int(h),p,50,IND):
                    rawpt=external(w,r,s,p,CT)
                    assert sub==rawpt[:n]
                    assert crypt(w,r,s,p,rawpt)==CT==external(w,r,s,p,rawpt)
                    assert external(w,r,IND[:3],p,s)==IND[4:]
                    alias.add((w,r,s,p));perphys[len(delta)]+=1
                    details.append(dict(w=w,r=r,s=s,p=p,raw=rawpt,whole_id=int(h)))
        results.append(dict(w=w,local_id=j,plug=p,copies=cnt,raw=sub,errors=delta,settings=details))
    obj=dict(campaign=tag,guess=TERM,max_errors=radius,masks=len(tasks),maximal_sets=math.comb(33,radius),
             hits_with_repeats=raw,unique_path_boards=len(copies),unique_board_orders=len(allboards),distance_hist=dict(perpath),
             expanded_paths=paths,physical_by_distance=dict(perphys),physical=len(alias),settings=sorted(alias),checks=results)
    print(now(),{k:v for k,v in obj.items() if k not in ('settings','checks')},flush=True)
    (OUT/(tag+'-audit.json')).write_text(json.dumps(obj,indent=2))
    return alias
def ring_variants():
    # Independently enumerate every physical pre-press display and derive its
    # rings from the starting core, including turnover on the first press.
    core=np.array(next(path(W,'PJG','XVN',1)),'i4')
    displays=np.arange(17576,dtype='i4');dims=np.array([676,26,1],'i4')
    rings=np.array([(np.array(step(W,num(display(t))))-core)%26 for t in displays],dtype='i4')@dims
    bs=np.tile(np.array(board(PL),'u1'),(17576,1))
    h=peer.decodeind(W,rings,bs,IND,'B')
    same=((h[:,None]//dims%26)==(displays[:,None]//dims%26)).sum(1)
    ids=peer.project(W,len(CT),rings,displays);pt=decipher(W,CT,ids,bs)
    raw=(pt[:,:33]!=np.array(num(TERM))).sum(1)
    hist=collections.Counter((int(a),int(b)) for a,b in zip(same,raw))
    cases=[]
    for j in np.flatnonzero((same==3)|((same>=2)&(raw<=5))):
        st=display(j);r=display(rings[j]);x=external(W,r,'RGN',PL,st)
        v=strpt(pt[j]);assert external(W,r,st,PL,v)==CT
        cases.append(dict(ring=r,start=st,order=W,plug=PL,header_given='RGN KUI',header_obtained=x,
                          decoded_indicator=display(h[j]),header_decoded_matches=int(same[j]),raw=v,changes=int(raw[j])))
    obj=dict(initial_core_after_first_press=letters(core),physical_starts=len(displays),
        counts=[dict(derived_start_matches=a,dist_to_33=b,n=k) for (a,b),k in sorted(hist.items())],
        selected=cases)
    (OUT/'same-core.json').write_text(json.dumps(obj,indent=1))
    return {(W,v['ring'],v['start'],PL) for v in cases if v['header_decoded_matches']==3}
def evidence(w,r,s,p):
    data=replay.check('KLJBO',w,r,p,start=s)
    assert data['indicator_match'] and not data['disagreements'] and not data['full_body_byte_match']
    literal=data['raw_decryption']
    actual=replay.check('KLJBO',w,r,p,start=s,provided=literal)
    assert actual['stored_ciphertext']==actual['regenerated_ciphertext']==CT
    assert actual['validation']=='observed slots only'
    asserted=TERM+literal[33:];proposed=replay.check('KLJBO',w,r,p,start=s,provided=asserted)
    print(now(),w,r,s,groups(literal),proposed['disagreements'],flush=True)
    no41=CT[:40]+CT[41:]
    shifted=external(w,r,s,p,no41)
    assert crypt(w,r,s,p,no41)==shifted
    print('Hypothetical removal of hole 41 only',shifted,flush=True)
    return dict(verified_solution=False,observed_grid=actual,hypothesis_1_to_33=proposed,
                missing_letters_inferred=False,keyboard_shape=lines.shape(s),
                overlapping_ring_letters=sorted(set(r)&set('WHJIRDBUL')),
                speculative_omit_41=dict(cipher=no41,text=shifted,reason='If hole 41 was a spurious marker, NWK produces MKO at 41-43. This changes the grid.'))
def main():
    OUT.mkdir(exist_ok=True)
    if len(sys.argv)>1:
        for t in sys.argv[1:]:local(t)
        return
    a=local('k-abend');b=ring_variants()
    print('From local menu',a,'From fixed core and exact indicator',b,flush=True)
    rows=[evidence(*x) for x in sorted(a)]
    (OUT/'replays.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':main()
