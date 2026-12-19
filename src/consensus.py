"""Compare independent plugboard optimizations at the same effective
rotor path. A high agreement can also indicate a stable false optimum.
No agreement statistic counts as evidence of authenticity by itself.
"""
from lex import *
def data(name):
    d=ROOT/'results'/name
    return d,json.loads((d/'settings.json').read_text())
def scan(w,a,alg):
    d,cfg=data(a.focus)
    if not (d/(w+'.npz')).is_file():return
    with np.load(d/(w+'.npz')) as z:
        ids=z['ids'];boards=z['boards'];score=z['score']
        physical=z['physical'] if 'physical' in z else None
    ct=cfg['ct'];norm=cfg.get('ref','B')
    if physical is None:ok=np.ones(len(ids),bool)
    else:ok=score>=300000
    hist=np.zeros(27,'i8');shared=np.zeros(14,'i8')
    results=collections.defaultdict(list)
    for name in a.bases:
        path,old=data(name);assert old['ct']==ct and old.get('ref','B')==norm
        f=path/(w+'.npz')
        if not f.exists():continue
        with np.load(f) as z:
            x=z['ids'];y=z['boards'];v=z['score']
        assert len(np.unique(x))==len(x),'references must be unique per normalized path'
        index=np.full(len(schedules(len(ct))[0])*17576,-1,'i4')
        index[x]=np.arange(len(x),dtype='i4')
        pair=index[ids];p=np.flatnonzero((pair>=0)&ok)
        if not len(p):continue
        i=ids[p];j=pair[p];b=boards[p];h=y[j]
        same=(b==h);contact=same.sum(1);plugsame=(same&(b>np.arange(26))).sum(1)
        hist+=np.bincount(contact,minlength=27);shared+=np.bincount(plugsame,minlength=14)
        x1=decipher(w,ct,i,b,norm);x2=decipher(w,ct,i,h,norm)
        txt=((x1==x2)&(x1!=26)).sum(1)
        fit=alg.apply(x1);f,prior,g,m,c,l,diff,fb=fit.T
        blend=f-.24*prior+.21*m
        crit=dict(agree=plugsame*3+contact*.54+txt*.58+.45*blend,
                  text=txt+blend*.8,leads=plugsame*10+contact+blend*.1,reliable=.65*txt+blend+.8*plugsame)
        for label,val in crit.items():
            k=min(6,len(val))
            for q in np.argpartition(-val,k-1)[:k]:
                st,rg=setting(physical[p[q]],cfg['choices']) if physical is not None else ('---','---')
                rec=(round(float(val[q]),2),w,int(i[q]),rg,st,int(plugsame[q]),int(contact[q]),int(txt[q]),strpt(x1[q]),plugs(b[q]),name,strpt(x2[q]),plugs(h[q]),int(score[p[q]]),int(v[j[q]]))
                results[label].append(rec)
    return dict(hist=hist.tolist(),shared=shared.tolist(),top=results)
def main(a):
    d,cfg=data(a.focus);alg=Lex()
    sub=d/('compare-'+'-'.join(a.bases));sub.mkdir(exist_ok=True)
    until=dt.datetime.fromisoformat(a.until).timestamp()
    hist=np.zeros(27,'i8');shared=np.zeros(14,'i8');ranks=collections.defaultdict(list)
    for w in ORDERS:
        f=sub/(w+'.json')
        if f.exists():row=json.loads(f.read_text())
        else:
            if time.time()>=until or (sub/'STOP').exists():break
            row=scan(w,a,alg)
            if row is None:continue
            f.write_text(json.dumps(row))
        hist+=row['hist'];shared+=row['shared']
        for k,z in row['top'].items():ranks[k].extend(z)
    lines=[f'{a.focus} compared with {a.bases}. {hist.sum()} same effective path. Equal board entries 0 to 26 = {hist.tolist()}. Shared pairs 0 to 13 = {shared.tolist()}',
        'label score order path ring start sharedPairs sharedContacts sameObserved raw1 board1 reference raw2 board2 score1 score2']
    print(lines[0]);seen=set()
    for label,v in ranks.items():
        for j,x in enumerate(sorted(map(tuple,v),reverse=True)[:70]):
            s=label+' '+' '.join(map(str,x));lines.append(s)
            if x[8] not in seen and j<5:
                assert plain(x[1],x[2],x[9],cfg['ct'],cfg['ref'])==x[8]
                assert plain(x[1],x[2],x[12],cfg['ct'],cfg['ref'])==x[11]
                if x[3]!='---':
                    g,c=cfg['ind'].split()
                    assert external(x[1],x[3],g,x[9],c,cfg['ref'])==x[4]
                print(s);seen.add(x[8])
    (sub/'review.txt').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('focus');p.add_argument('bases',nargs='+')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    main(p.parse_args())
