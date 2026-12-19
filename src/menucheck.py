"""Rank exact complete-board survivors of independent local crib runs.

Score technical hypotheses both in the full message and only on the
letters not fixed by the menu. The second score is descriptive because
the filter may have required extra matches on some of those letters.
Every entry in the output is an actual raw reading. Do not present the
right-hand guesses as decryptions.
"""
from cribs import *
import pattern
from search import sha

def collect(d):
    cfg=json.loads((d/'plan.json').read_text())
    rows=[json.loads(l) for l in (d/'journal.jsonl').read_text().splitlines()]
    jobs=collections.defaultdict(list)
    for r in rows:
        if not r.get('count',0):continue
        j=r['job'];meta=cfg['tasks'][j]
        with np.load(d/f'{j:06d}.npz') as z:
            for w in z.files:jobs[w].append((j,meta,z[w]))
    return cfg,rows,jobs

def stream(w,ar,n):
    jj=[];ii=[];bb=[];mm=[];t=0
    for j,x,z in ar:
        mask=np.zeros(n,bool);o=x['at']-1
        for k,c in enumerate(x['crib']):
            if c in ABC:mask[o+k]=1
        for _,b in x.get('pairs',[]):mask[o+b]=1
        for loc,bs in expand(z):
            for sl,ix in lift(loc,n,x['k'],o):
                jj.append(np.full(len(sl),j,'i4'));ii.append(ix);bb.append(bs[sl])
                mm.append(np.broadcast_to(mask,(len(sl),n)));t+=len(sl)
                if t>=60000:
                    yield tuple(np.concatenate(v) for v in (jj,ii,bb,mm))
                    jj=[];ii=[];bb=[];mm=[];t=0
    if t:yield tuple(np.concatenate(v) for v in (jj,ii,bb,mm))

def examine(tag,filename):
    d=ROOT/'results'/tag
    cfg,rows,jobs=collect(d);ct=cfg['ct'];n=len(ct);ref=cfg['ref'];assert n<=64
    form=pattern.patterns(filename)
    assert all(len(q)<=n for _,__,phrases,___ in form for q in phrases)
    buckets=collections.defaultdict(list);nfull=nfit=0
    for w,ar in sorted(jobs.items()):
        for jj,ii,bb,mm in stream(w,ar,n):
            pt=decipher(w,ct,ii,bb,ref)
            h=testind(w,n,ii,bb,cfg['ind'],ref);good=h[:,0]>0
            nfull+=len(jj);nfit+=int(good.sum())
            x=pt.copy();x[mm]=26
            for j in np.unique(jj):
                task=cfg['tasks'][j];o=task['at']-1
                q=strpt(pt[np.where(jj==j)[0][0],o:o+task['k']])
                assert all(a==b or a in '.?-' or b=='-' for a,b in zip(task['crib'],q))
            for key,span,phrases,bins in form:
                for typ,arr in [('full',pt),('free',x)]:
                    sc=pattern.score(arr,bins,span)
                    for required in [False,True]:
                        lab=key+'-'+typ+('-header' if required else '')
                        values=sc[:,0].copy()
                        if required:values[~good]=-100000
                        m=min(22,len(values))
                        for i in np.argpartition(-values,m-1)[:m]:
                            if values[i]==-100000:continue
                            pattern.verify(strpt(arr[i]),phrases,sc[i])
                            v,j,hit,off=map(int,sc[i])
                            buckets[lab].append((v,hit,w,int(ii[i]),display(h[i,3]),display(h[i,2]),strpt(pt[i]),plugs(bb[i]),int(jj[i]),phrases[j],off+1,int(h[i,0])))
                    for lab in list(buckets):
                        if len(buckets[lab])>10000:buckets[lab]=sorted(buckets[lab],reverse=True)[:2000]
    lines=[f'{tag} {len(rows)}/{len(cfg["tasks"])} menus. {nfull} expanded readings, {nfit} indicator-compatible before deduplication.',
        f'{filename} {sha(ROOT/"data"/filename)}',
        'metric adjusted matches wheels path rings key ACTUAL_RAW plugs job HYPOTHESIS at header_fits']
    print(lines[0]);seen=set()
    for lab,items in sorted(buckets.items()):
        shown=set()
        for v in sorted(items,reverse=True):
            if (v[2],v[3],v[7]) in shown:continue
            shown.add((v[2],v[3],v[7]));line=lab+' '+' '.join(map(str,v));lines.append(line)
            if len(shown)<=2 and v[6] not in seen:
                assert plain(v[2],v[3],v[7],ct,ref)==v[6]
                if v[-1]:
                    assert crypt(v[2],v[4],v[5],v[7],ct,ref)==v[6]
                    assert crypt(v[2],v[4],cfg['ind'][:3],v[7],v[5],ref)==cfg['ind'][4:]
                print(line);seen.add(v[6])
            if len(shown)>=40:break
    (d/('matched-'+Path(filename).stem+'.txt')).write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    for tag in sys.argv[2:]:examine(tag,sys.argv[1])
