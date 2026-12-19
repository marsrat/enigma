"""Re-encrypt all retained two-gap local improvements.
Use physical window letters at every press and no normalized schedule
in the text verification. Compare with every fixed character. The
artificial blank positions remain hypotheses even after a matching replay.
"""
from rank import *
import peer,physical,drift,qgram,anchor,sys
from search import now,sha
def replay(w,cfg,pa,bs,gaps,text,scores):
    ct=cfg['ct'];n=len(ct)+2;ref=cfg['ref'];q=qgram.table(cfg['gap_quad'])
    z=pa%17576;start=np.array([num(k) for k in cfg['choices']],'i4')[pa//17576]
    assert text.shape==(len(pa),n) and gaps.shape==(len(pa),2)
    assert np.all((0<=gaps[:,0])&(gaps[:,0]<=gaps[:,1])&(gaps[:,1]<=len(ct)))
    a,b,c=((z//k%26).astype('i4') for k in (676,26,1))
    h=np.arange(len(pa));j=np.arange(26)
    assert np.all((bs>j).sum(1)==10) and np.all(bs[h[:,None],bs]==j)
    rot=scrambler(w,ref);g,e=cfg['ind'].split()
    def enc(l,m,r,x):
        turn=m==NOTCH[w[1]]
        l=(l+turn)%26;m=(m+(turn|(r==NOTCH[w[2]])))%26;r=(r+1)%26
        row=((l+a)%26*26+(m+b)%26)*26+(r+c)%26
        return l,m,r,bs[h,rot[row,bs[h,x]]]
    l,m,r=(np.full(len(pa),v,'i4') for v in num(g))
    for i in range(3):
        l,m,r,d=enc(l,m,r,start[:,i])
        assert (d==ABC.index(e[i])).all()
    cipher=np.array([ABC.index(x) if x!='-' else 26 for x in ct]+[26,26],'i4')
    l,m,r=start.T;g1,g2=gaps.T
    for i in range(n):
        orig=i-(g1<i).astype('i4')-(g2+1<i).astype('i4')
        expect=np.where((g1==i)|(g2+1==i),26,cipher[orig])
        pt=text[:,i].astype('i4')
        l,m,r,d=enc(l,m,r,pt%26)
        assert (np.where(pt==26,26,d)==expect).all(),(w,i)
    p=text.astype('i4');a,b,c,d=p[:,:-3],p[:,1:-2],p[:,2:-1],p[:,3:]
    valid=(a<26)&(b<26)&(c<26)&(d<26)
    codes=((a*26+b)*26+c)*26+d
    v=np.where(valid,q[np.minimum(codes,26**4-1)],105).sum(1)-2*105
    assert np.array_equal(scores,300000+v)
    return v
def run(tag):
    d=ROOT/'results'/tag;cfg=json.loads((d/'settings.json').read_text())
    out=d/'replay';out.mkdir(exist_ok=True);records=[]
    for f in sorted(d.glob('???.npz')):
        w=f.stem;dest=out/(w+'.json')
        if dest.is_file():
            data=json.loads(dest.read_text());assert data['input_digest']==sha(f)
        else:
            with np.load(f) as z:
                pt=z['text'];pa=z['physical'];b=z['boards'];gp=z['gaps'];sc=z['score']
                ring,st=physical.physical(cfg,pa)
                assert np.array_equal(z['ids'],peer.project(w,pt.shape[1],ring,st.astype('i4')@np.array([676,26,1],'i4')))
            start=time.time()
            for j in range(0,len(pt),4000):
                sl=slice(j,j+4000);replay(w,cfg,pa[sl],b[sl],gp[sl],pt[sl],sc[sl])
            data=dict(order=w,input_digest=sha(f),checked=len(pt),top={})
            vals=rank_matrix(features(pt),np.zeros((len(pt),4),'i4'));vals['objective']=sc-300000
            for layer in ('language','word','repeat','quad','objective'):
                j=vals[layer].argmax();s,r=anchor.setting(pa[j],cfg['choices']);p=plugs(b[j]);raw=strpt(pt[j])
                assert external(w,r,s,p,raw,cfg['ref'])==drift.missing(cfg['ct'],*gp[j])
                assert external(w,r,cfg['ind'][:3],p,s,cfg['ref'])==cfg['ind'][4:]
                data['top'][layer]=dict(value=float(vals[layer][j]),order=w,ring=r,start=s,plug=p,gaps=gp[j].tolist(),raw=raw)
            temp=dest.with_suffix('.part');temp.write_text(json.dumps(data,indent=1));temp.replace(dest)
            print(now(),w,len(pt),round(time.time()-start,2),data['top']['language']['raw'],flush=True)
        records.append(data)
    if not records:return
    result=dict(orders=len(records),checked=sum(x['checked'] for x in records),top={})
    print(now(),result,flush=True)
    for k in records[0]['top']:
        top=sorted([x['top'][k] for x in records],key=lambda v:-v['value'])
        result['top'][k]=top
        print(k,round(top[0]['value'],3),top[0]['raw'],flush=True)
    (out/'summary.json').write_text(json.dumps(result,indent=1))
if __name__=='__main__':run(sys.argv[1])
