"""Hypothesis families for the 20-character 4/5 July LXACA body.
Keep the transmitted ciphertext intact. An omitted character in a report
name is a speculative *pre-keying* omission. This is a different model
from a lost character in the received transmission.
Reuse submenus across neighboring phrases. Check coverage explicitly.
"""
from covers import *
from lxaudit import enum
from collections import Counter
def reports():
    base='WOBLEIBTZAHLENMELDUNG'
    out=[base[:i]+base[i+1:] for i in range(len(base))]
    # Specific reports in T314-1387, pp. 355-358 and 390-400, and
    # closely related questions from the published decrypted examples.
    variants='ZAHLENMELDUNG ZAHLENMELDUN ZAHLENMELDG ZAHLENMELD ZAHLENMLDG ZAHLENMELDNG ZAHLENMELDUNGEN ZAHLENMELDE ZAHLENBERIQT ZAHLEN TAGESMELDUNG TAGESMELD TAGESMELDG TAGESMELDUNGEN TAGESMLDG TAGESBERIQT ABENDMELDUNG MELDUNG MELDUNGEN MELDUNGENDES MELDUNGIB ROEMEINSBERTA EINSBERTA EINSXBERTA ROEMXEINSXBERTA TAEGLIQEMELDUNG TAEGLMELDUNG DREITAGESMELDUNG DREITA EGIGEMELDUNG DREITAGE MELDUNGENDREI VIERTAGESMELDUNG VIERTE MELDUNGFUERDREI MELDUNGFUERVIER MELDUNGVONDREI MELDUNGVONVIER VERSORGUNGSMELDUNG MUNITIONSMELDUNG VERLUSTMELDUNG NAQMELDUNG NACHMELDUNG FEHLMELDUNG FEHLANZEIGE QUELLE QUELLEXABT QUARTXABT VERBRAUQ BEUTEMELDUNG'.replace('DREITA E','DREITAE').split()
    for stem in variants:
        for a in ['WOBLEIBT','WOBLEIBTX','WOXBLEIBT','WOBLEIBEN','WOBLEIBTDIE','WOBLEIBTDER','WOIST','WOSIND','WOISTDIE','WOBLEIBTD','WO','WOX','BITTEUM','ERBITTE','SOFORT','NOQKEINE','BISHERKEINE','FEHLT','WANNKOMMT','WANNKOMMEN','WANN','NOQ','KEINE','WIEDERHOLE','']:
            for b in ['','X','XX','FRAGE','XFRAGE','FRAGEX','FEHLT','NOQFEHLT','SOFORT','MELDEN','MELDENX','HER','HERX','HERFRAGE','HIER','ERBETEN','ERWARTET','ERHALTEN','AUS','NOQAUS','FEHLTNOQ','UEBERFAELLIG','ERFORDERLIQ','DURQFUNK','ABGEBEN','FUNKEN','NIQTHIER','NIQTDA','NOQNIQTDA','EINGEGANGEN','NOQNIQTHIER','BISHERNIQTDA','UEBERSENDEN','DRINGEND']:
                z=a+stem+b
                if len(z)==20:out.append(z)
    excluded={'WOBLEIBTTAGESMELDUNG','WOBLEIBTMELDUNGFRAGE','WOBLEIBTABENDMELDUNG'}
    return list(dict.fromkeys(x for x in out if x not in excluded))
def prepare(ct,targets,err,edges):
    initial=set()
    for other in ('lx2','lx3'):
        fn=ROOT/'results'/other/'tested.txt';ck=fn.parent/'next'
        if ck.exists() and fn.exists():initial.update(fn.read_text().split()[:int(ck.read_text())])
    past=sorted(initial)
    output=[]
    allsets=[]
    rng=123114
    for k,x in enumerate(targets):
        known=[j for j,(a,b) in enumerate(zip(x,ct)) if a!=b]
        forced=len(ct)-len(known);r=err-forced
        if r<0:continue
        # Each row must be disjoint from the unknown true bad set in
        # some menu. An existing raw exact mask, saved in lx2/lx3 with
        # no solutions, may already account for a few configurations.
        old=[q for q in past if all(u=='.' or u==v for u,v in zip(q,x))]
        plans=old[:]
        for mask,loop,gain,left in design(known,ct,x,r,edges,rng+k,old):
            output.append(dict(mask=mask,owner=k,loop=loop,gain=gain))
            past.append(mask);plans.append(mask)
        count=0
        for omit in combinations(known,r):
            assert any(all(c[i]=='.' for i in omit) for c in plans)
            count+=1
        allsets.append(dict(phrase=k,forced=forced,combinations=count))
    return output,allsets
def main(a):
    d=ROOT/'results'/a.tag;d.mkdir(exist_ok=True);journal=d/'journal.jsonl'
    ct=messages()['LXACA']['ct'];ind=messages()['LXACA']['ind'];g,e=ind.split()
    targets=reports() if not a.file else (ROOT/'data'/a.file).read_text().split()
    targets=targets[:a.limit or None]
    assert all(len(t)==20 and set(t)<=set(ABC) for t in targets)
    settings=dict(target='LXACA',ind=ind,ref=a.ref,ct=ct,targets=targets,errors=a.errors,edges=a.edges)
    meta=d/'plan.json'
    if meta.exists():
        old=json.loads(meta.read_text())
        for k in settings:assert settings[k]==old[k]
        tasks=old['tasks'];covers=old['covers']
    else:
        tasks,covers=prepare(ct,targets,a.errors,a.edges)
        meta.write_text(json.dumps(dict(**settings,tasks=tasks,covers=covers),indent=1))
    print(now(),len(targets),'guesses',len(covers),'eligible',len(tasks),'submenus',sum(z['combinations'] for z in covers),'bad sets',flush=True)
    prev={json.loads(r)['job'] for r in journal.read_text().splitlines()} if journal.exists() else set()
    stop=dt.datetime.fromisoformat(a.until).timestamp()
    if a.plan:return
    arr=np.array([num(t) for t in targets],dtype='u1')
    for i,x in enumerate(tasks):
        if i in prev:continue
        if (d/'STOP').exists() or time.time()>=stop:print(now(),'paused',i);return
        begin=time.time();res=run(ct,x['mask'],0,a.ref,ORDERS,a.threads,cap=a.cap)
        matches=[];count=0
        for w,z in res.items():
            for ids,b in expand(z):
                if not len(ids):continue
                count+=len(ids);text=decipher(w,ct,ids,b,a.ref)
                # Test every phrase on boards admitted by a shared menu.
                for offset in range(0,len(ids),400):
                    frag=text[offset:offset+400]
                    dif=(frag[:,None,:]!=arr).sum(axis=2)
                    for j in np.flatnonzero(dif.min(1)<=a.errors):
                        m=offset+j;pt=strpt(text[m]);p=plugs(b[m]);idx=int(ids[m])
                        assert plain(w,idx,p,ct,a.ref)==pt
                        fresh=recover(w,idx,p,20,ind,a.ref)
                        for ring,start,_ in fresh:
                            assert external(w,ring,start,p,pt,a.ref)==ct
                            assert external(w,ring,g,p,start,a.ref)==e
                        hit=dict(w=w,id=idx,plug=p,pt=pt,fits=fresh,
                            guesses=[(targets[jj],int(dif[j,jj])) for jj in np.flatnonzero(dif[j]<=a.errors)])
                        matches.append(hit)
                        if fresh:print('UNVERIFIED COINCIDENCE',hit,flush=True)
        rec=dict(job=i,**x,raw=sum(map(len,res.values())),expanded=count,hits=matches,secs=round(time.time()-begin,4),end=now())
        with journal.open('a') as f:f.write(json.dumps(rec)+'\n')
        if not i%10 or matches:print(rec['end'],i,x['mask'],len(matches),count,rec['secs'],flush=True)
    print(now(),'done',flush=True)
    summarize(a.tag)
def summarize(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'plan.json').read_text())
    rows=[json.loads(ln) for ln in (d/'journal.jsonl').read_text().splitlines()]
    hits={(h['w'],h['id'],h['plug']):h for r in rows for h in r['hits']}
    g,e=cfg['ind'].split();groups=Counter();restricted=Counter()
    for w,id,p in hits:
        for ring,st,enc in enum(w,id,p,20,g,cfg['ref']):
            groups[enc]+=1
            if len(set(ring))==3 and not set(ring)&set('WHJIRDBUL') and all(a!=b for a,b in zip(w,'354')):restricted[enc]+=1
    summary=dict(tag=tag,guesses=len(cfg['targets']),eligible=len(cfg['covers']),tested=len(rows),menus=len(cfg['tasks']),complete=len(rows)==len(cfg['tasks']),raw=sum(r['raw'] for r in rows),completions=sum(r['expanded'] for r in rows),distinct_body_hits=len(hits),physical=sum(groups.values()),indicator=groups[e],distinct_triplets=len(groups),restricted_triplets=len(restricted),restricted_fits=restricted[e])
    (d/'review.json').write_text(json.dumps(dict(summary=summary,hits=list(hits.values())),indent=2))
    print(summary,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='review':summarize(sys.argv[2])
    else:
        p=argparse.ArgumentParser()
        p.add_argument('tag');p.add_argument('--limit',type=int,default=0);p.add_argument('--file')
        p.add_argument('--errors',type=int,default=2);p.add_argument('--edges',type=int,default=14)
        p.add_argument('--plan',action='store_true');p.add_argument('--threads',type=int,default=4)
        p.add_argument('--ref',default='B');p.add_argument('--cap',type=int,default=50000)
        p.add_argument('--until',default='2026-12-19T00:18:15+00:00');main(p.parse_args())

