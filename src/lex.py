"""Viterbi tokenization for short, garbled field German.
A candidate word must have at least one intact three-letter run, or be
an exact two-letter word. DP maximizes a substitution-tolerant objective
over compatible, non-overlapping words and an unknown-letter fallback.
Compare to a lower-order character model which can also favor optimized
nonsense. These are ranking scores, never proof. Guessed text in lexical
annotations is kept separate from exact raw board output.
"""
from rank import *
from gram import counts,norm,corrupt
import argparse,concurrent.futures as cf
from search import now,sha
from peer import lookup
from anchor import setting
api=C.CDLL(str(ROOT/'build/lex.dll')).tokenize
api.argtypes=[C.c_int,C.c_int]+[C.c_void_p]*6+[C.c_float,C.c_float,C.c_void_p,C.c_void_p]
api.restype=None
def words(cap):
    def legal(s):return 2<=len(s)<=32 and set(s)<=set(ABC)
    weights=collections.Counter()
    for i,line in enumerate((ROOT/'sources/jbiyh/data/vocab_all.txt').read_text(encoding='utf8').splitlines()):
        if not line.strip():continue
        s,f=line.split();f=float(f);special=s.isupper() and f==100000
        if not special and i>=cap:continue
        s=s.replace('ß','SZ').upper().replace('Ü','UE').replace('Ö','OE').replace('Ä','AE')
        for t in {s,s.replace('CH','Q')}:
            if not legal(t):continue
            weights[t]+=7 if special else .21*(f/10000)**.57
    for t in (ROOT/'data/fieldwords.txt').read_text().split():
        if legal(t):weights[t]+=8.5
    for t in ('AN IN AM UM BEI ZU AUF WO WIE WAS WANN WELQE SIND WIRD SICH SIQ VOM VON IM BIS AB UHR MIT ZUM ZUR FUER GEGEN UND DER DIE DAS DEM AUF ODER BEIM KANN BITTE SOLL IST SEIT SEINE EINE NOQ NIQT SOFORT HIER UEBER DURQ DURCH NACH NAQ WENN SEIN DEN DES EIGENE EIGENEN NEUEN NEUER AMT STELLE GEBEN MELDEN KOMMEN AUSSEN AUSSER AUS KOENNEN UEBERNAHME UEBERNEHMEN FRAGE EINTREFFEN FUER HEUTE FEHLT FEHLEN GEGEND ABSCHNITT GEF AEUSSERSTE WEG OST WEST NORD SUED BAHN STRASZE PLATZ NOERDL SUEDL OSTW WESTL GRUPPE TAGE TAG TAGES NAEHE NOERDL STRIQ TEL MUN QU SAN ART ARTL INF RGT KM MTR FU FEB ROEM EINS BERTA ROEM QUELLE ABT BETRIEBSSTOFF FRAGE UHR EINS ZWO DREI VIER FUENF SEQS SIEBEN AQT NEUN NULL NULL').split():
        if legal(t):weights[t]+=22
    for t in 'DANNABURG OSTROV KEDAINY KEDAINIAI TAUROGGEN DUENABURG UTENA ZARASAI WILKOMIERZ JONAWA KAUNAS TILSIT TAPLAKEN TAPIAU EYDTKUHNEN DUENA DAUGAVPILS KEDANI NOQKEINE ZWISQEN BETRIEBSSPRUQ SPREQEN FERNSPREQSTOERUNG GEZ TONI SIEGFRIED PRIORITAET VORZIEHEN VORGEZOGEN SOEBEN HERAN HERANFUEHREN UEBERSQREITEN UNTERSTUETZUNG AUSGANG EINGANG STRASZENGABEL WASSER OSTEN WESTEN ANFORDERUNG VORAUSSIQTLIQ KRAFTSTOFF AUSGELADEN EMPFAENGT EINGETROFFEN EINGEGANGEN AUSGABE ROEMEINSBERTA ANGEFORDERT EINTREFFEND ERBITTE ZURUEKMARSQ ABGEBEN UEBERMITTELN BEUTELAGER MELDEKOPF FUNKSPRUQ FERNMELDUNG'.split():
        if legal(t):weights[t]+=6
    # The common separator is accounted for in the fallback.
    return weights
def background():
    bi,tri=counts()
    u=norm(bi.sum(0)+bi.sum(1))
    b=corrupt(norm(bi)+.01*np.outer(u,u),.14)
    t=corrupt(norm(tri)+.06*norm(b[:,:,None]*b[None,:,:]/np.maximum(.000001,u[None,:,None])),.14)
    p=np.zeros((27,27,27),'f4')
    p[26,26,:26]=np.log((.90*u+.10/26)*26)
    p[26,:26,:26]=np.log(26*b/b.sum(1,keepdims=True))
    p[:26,:26,:26]=np.log(26*t/t.sum(2,keepdims=True))
    fb=np.r_[.63*np.log(26*(.76*u+.24/26))-.42,0].astype('f4')
    fb[23]+=.3
    return fb,p
class Lex:
    def __init__(self,cap=2400,err=.165):
        weights=words(cap)
        self.words=sorted(weights);vocab=[];records=[]
        self.costs=[]
        den=sum(weights.values())
        for j,w in enumerate(self.words):
            d=math.log(.745*weights[w]/den);self.costs.append(d)
            base=len(vocab);xs=num(w);vocab.extend(xs)
            if len(w)==2:records.append((17576+26*xs[0]+xs[1],base,0,len(xs),j,d))
            else:
                for k,(x,y,z) in enumerate(zip(xs,xs[1:],xs[2:])):
                    records.append(((26*x+y)*26+z,base,k,len(xs),j,d))
        loc=np.array([r[1:] for r in sorted(records)],dtype=[('off','i4'),('k','i4'),('l','i4'),('j','i4'),('d','f4')])
        off=np.r_[0,np.bincount([r[0] for r in records],minlength=18252)].cumsum(dtype='i4')
        self.ok=math.log(26*(1-err));self.bad=math.log(26*err/25)
        self.args=(off,loc,np.array(vocab,'u1'),*background())
    def apply(self,pts,links=False):
        assert pts.dtype=='u1' and pts.ndim==2 and pts.shape[1]<=256 and pts.flags.c_contiguous
        out=np.empty((len(pts),8),'f4');tr=np.empty_like(pts,dtype='i4') if links else None
        api(*pts.shape,*ptr(pts,*self.args),self.ok,self.bad,out.ctypes.data,tr.ctypes.data if links else None)
        return (out,tr) if links else out
    def explain(self,x,tr):
        pos=0;parts=[]
        while pos<len(x):
            if tr[pos]<0:
                j=pos+1
                while j<len(x) and tr[j]<0:j+=1
                parts.append('['+strpt(x[pos:j]).lower()+']');pos=j
            else:
                w=self.words[tr[pos]];parts.append(w);pos+=len(w)
        return ' '.join(parts)
def test(alg):
    rng=np.random.default_rng(156)
    check=json.loads((ROOT/'data/controls.json').read_text())
    for n in [20,50,52,107,200]:
        xs=rng.integers(0,27,(400,n),dtype='u1')
        for t in xs:
            j=int(rng.integers(0,n-14));t[j:j+14]=num('SOFORTMELDENXX');t[j+int(rng.integers(0,14))]=26
        scores,tr=alg.apply(xs,True)
        for x,H,z in zip(xs,tr,scores):
            raw=strpt(x);base=alg.args[-2];cond=alg.args[-1];q=0;bg=0;numw=0;hits=0;bad=0;i=0;s=0
            for i,a in enumerate(x):
                b=x[i-1] if i else 26;c=x[i-2] if i>1 and b!=26 else 26
                e=float(cond[c,b,a]);q+=e
                val=float(base[a])+e*.26;bg+=val
                if H[i]>=0:
                    w=alg.words[H[i]];m=raw[i:i+len(w)]
                    assert len(m)==len(w)
                    matches=sum(a==b for a,b in zip(w,m));miss=len(m)-m.count('-')-matches
                    hits+=matches;bad+=miss;numw+=1
                    s+=matches*alg.ok+miss*alg.bad+alg.costs[H[i]]
                elif sum(i-j<len(alg.words[H[j]]) for j in range(max(0,i-31),i) if H[j]>=0)==0:s+=val
            assert np.allclose([s,q,numw,hits,bad,bg],z[[0,1,4,5,6,7]],atol=.001),(z,s,q,numw,hits,bad,bg)
    print('2000 tokenizations independently rescored. Vocabulary',len(alg.words))
    for k in 'JBIYH TUGFI AWTZK HXZKV NZGRZ ANERF WRMKX'.split():
        x=np.array([[ABC.index(c) if c!='-' else 26 for c in check[k]['pt']]],'u1')
        s,h=alg.apply(x,True);print(k,s[0].round(1).tolist(),alg.explain(x[0],h[0]))
def ranks(x):
    l,b,g,m,c,h,d,f=x.T
    return dict(raw=l,net=l-.66*b+.25*m,long=m+.2*(l-.5*b),cover=h+.18*g-.54*d+.16*l,field=g+.26*m+.24*b)
def process(d,sub,cfg,file,alg,a,until):
    start=time.time();w=file.stem;ct=cfg['ct'];ref=cfg.get('ref','B');ind=lookup(cfg['target'])['ind']
    with np.load(file) as z:
        ids=z['ids'];bs=z['boards'];sc=z['score'];pts=z['text'] if 'text' in z else None
        phys=z['physical'] if 'physical' in z else None
        gaps=z['gaps'] if 'gaps' in z else None
    n=len(ids);keepers=collections.defaultdict(list);compatible=0
    for off in range(0,n,a.chunk):
        if time.time()>until or (sub/'STOP').exists():return
        sl=slice(off,off+a.chunk);p=bs[sl];idx=ids[sl]
        text=pts[sl] if pts is not None else decipher(w,ct,idx,p,ref)
        if phys is None:
            at=testind(w,text.shape[1],idx,p,ind,ref);ok=at[:,0]>0
        else:ok=sc[sl]>=300000
        compatible+=int(ok.sum())
        feat=alg.apply(text)
        for label,score in ranks(feat).items():
            for required in ([True] if ok.all() else [True,False]):
                chosen=score.copy();lab=('fit-' if required else '')+label
                if required:chosen[~ok]=-1e6
                cnt=min(8,len(score))
                for j in np.argpartition(-chosen,cnt-1)[:cnt]:
                    if chosen[j]<-1e5:continue
                    if phys is None:st,rg=display(at[j,2]),display(at[j,3])
                    else:st,rg=setting(phys[off+j],cfg['choices'])
                    keepers[lab].append((round(float(chosen[j]),3),w,int(idx[j]),rg,st,int(off+j),strpt(text[j]),
                       plugs(p[j]),np.round(feat[j].astype(float),2).tolist(),int(sc[off+j]),bool(ok[j]),
                       [] if gaps is None else gaps[off+j].tolist()))
    result=dict(order=w,count=n,compatible=compatible,leaders={k:sorted(v,reverse=True)[:8] for k,v in keepers.items()})
    (sub/(w+'.part')).write_text(json.dumps(result));(sub/(w+'.part')).replace(sub/(w+'.json'))
    print(now(),d.name,w,n,compatible,round(time.time()-start,3),flush=True)
def summary(sub,alg):
    jobs=[];groups=collections.defaultdict(list)
    for file in sub.glob('???.json'):
        job=json.loads(file.read_text());jobs.append(job)
        for k,rows in job['leaders'].items():groups[k]+=rows
    summary=f"{sub.parent.name} {len(jobs)} orders / {sum(j['count'] for j in jobs)} candidates / {sum(j['compatible'] for j in jobs)} compatible"
    print(summary,flush=True)
    lines=[summary,'metric score order path ring start index ACTUAL_RAW plugs [lex,base,gain,max,words,hits,errors,fallback] optimizerScore headerOK [extraGaps] | HYPOTHETICAL TOKENS ONLY']
    seen=set()
    for lab,rs in sorted(groups.items()):
        for j,r in enumerate(sorted(rs,reverse=True)[:50]):
            x=np.array([[ABC.index(c) if c!='-' else 26 for c in r[6]]],'u1')
            a,h=alg.apply(x,True);s=alg.explain(x[0],h[0])
            line=' '.join(map(str,[lab,*r]))+' | '+s
            lines.append(line)
            if j<4 and r[6] not in seen:print(lab,*r[:5],r[6]);seen.add(r[6])
    (sub/'review.txt').write_text('\n'.join(lines)+'\n')
def main():
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+');p.add_argument('--threads',type=int,default=2)
    p.add_argument('--chunk',type=int,default=25000);p.add_argument('--size',type=int,default=2400)
    p.add_argument('--err',type=float,default=.165);p.add_argument('--suffix',default='')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    a=p.parse_args();alg=Lex(a.size,a.err);until=dt.datetime.fromisoformat(a.until).timestamp()
    for tag in a.tags:
        if tag=='test':test(alg);continue
        d=ROOT/'results'/tag;sub=d/('lex'+a.suffix);sub.mkdir(exist_ok=True)
        cfg=json.loads((d/'settings.json').read_text());meta=sub/'options.json'
        options=dict(size=a.size,err=a.err,c=sha(ROOT/'src/lex.c'),py=sha(ROOT/'src/lex.py'))
        if meta.exists():assert options==json.loads(meta.read_text())
        else:meta.write_text(json.dumps(options))
        files=[f for f in sorted(d.glob('???.npz')) if not (sub/(f.stem+'.json')).exists()]
        with cf.ThreadPoolExecutor(a.threads) as pool:
            futures=[pool.submit(process,d,sub,cfg,file,alg,a,until) for file in files]
            for fut in futures:fut.result()
        summary(sub,alg)
if __name__=='__main__':main()
