"""Screen but do not certify. Use a second, word-based model, an exact
indicator filter, and a repeat feature. Independent replay via machine.py.
Heuristic scores are ranking tools; a high score never proves a break."""
from paths import *
import ctypes as C, re, math, sys,time,datetime as dt,collections
lib=C.CDLL(str(ROOT/'build/rank.dll'));v=C.c_void_p;i=C.c_int
lib.indicators.argtypes=[i,v,v,v,v,v,v,v,v];lib.indicators.restype=None
lib.dec.argtypes=[i,v,v,v,v,v,i,v];lib.dec.restype=None
lib.rankp.argtypes=[i,i,v,v,v,v];lib.rankp.restype=None
def ptr(*a):
    for x in a:
        assert x.flags.c_contiguous
        yield x.ctypes.data
def namecode(s):a,b,c=num(s);return (26*a+b)*26+c
def display(ix):return letters([ix//676,ix//26%26,ix%26]) if ix>=0 else '---'
@functools.lru_cache(None)
def lazy():
    a=np.zeros(17576,'u1')
    for s in (ROOT/'sources/jbiyh/data/keys-strict.txt').read_text().split():
        if len(s)==3 and s.isalpha() and s.isupper():a[namecode(s)]=1
    for t in json.loads((ROOT/'data/controls.json').read_text()).values():a[namecode(t['st'])]=2
    return a
def testind(w,n,ids,boards,indicator,ref='B'):
    m=schedules(n)[1]
    nd=np.cumsum([0]+list(map(len,m)),dtype='i4')
    mem=np.array([((a+NOTCH[w[1]])%26,(b+NOTCH[w[2]])%26,al,am) for ls in m for a,b,al,am in ls],dtype='u1')
    g,enc=indicator.split()
    seq=np.r_[np.array(list(path(w,'AAA',g,3))).ravel(),num(enc)].astype('u1')
    res=np.zeros((len(ids),4),'i4')
    base=scrambler(w,ref);lk=lazy()
    lib.indicators(len(ids),*ptr(ids,boards,nd,mem,base,seq,lk,res))
    return res
def decipher(w,ct,ids,boards,ref='B'):
    n=len(ct);st=schedules(n)[0]
    pt=np.empty((len(ids),n),'u1')
    x=np.array([ABC.index(c) if c!='-' else 26 for c in ct],dtype='u1')
    base=scrambler(w,ref)
    lib.dec(len(ids),*ptr(ids,boards,st,base,x),n,pt.ctypes.data)
    return pt
def strpt(y):return ''.join((ABC+'-')[i] for i in y)
@functools.lru_cache(None)
def models():
    dic={};freq=collections.Counter()
    def add(s,weight,mult=1.0):
        if len(s)<3 or not re.fullmatch('[A-Z]+',s):return
        dic[s]=max(dic.get(s,0),int(100*weight))
        freq[s]+=mult
    for line in (ROOT/'sources/jbiyh/data/vocab_all.txt').read_text(encoding='utf-8').splitlines():
        if not line.strip():continue
        raw,n=line.split();n=int(n);s=raw.upper().replace('Ü','UE').replace('Ö','OE').replace('Ä','AE')
        special=raw.isupper() and n==100000
        for x in set([s,s.replace('CH','Q')]):
            if special:add(x,(len(x)-2.9)*1.87+0.7,100)
            else:add(x,(len(x)-3.4)*1.80+0.34*math.log(n/7500.),math.log(1+n))
    for x in (ROOT/'data/fieldwords.txt').read_text().split():
        add(x,(len(x)-2.3)*2.04+0.5,650)
    for k,d in json.loads((ROOT/'data/controls.json').read_text()).items():
        if k in ('CASBL','ALQFI','JBIYH'):continue
        for s in d['pt'].split('-'):
            freq[s]+=350
            for run in s.split('X'):
                if len(run)>=6:
                    for j in range(len(run)-4):
                        for h in (5,6,7,9,12):
                            if j+h<=len(run):add(run[j:j+h],(h-3.4)*1.81,1)
    trie=[[0]*27]
    uni=np.ones(26);quad=np.zeros(26**4,dtype='f8')
    for s,f in freq.items():
        a=0
        xs=num(s)
        for c in xs:
            uni[c]+=f
            if not trie[a][c]:trie[a][c]=len(trie);trie.append([0]*27)
            a=trie[a][c]
        trie[a][26]=dic.get(s,0)
        for a,b,c,d in zip(xs,xs[1:],xs[2:],xs[3:]):
            quad[((a*26+b)*26+c)*26+d]+=f
    q=quad.reshape((26,)*4);uni/=uni.sum()
    def smooth(x):return x/x.sum(axis=-1,keepdims=True)
    p2=smooth(q.sum((0,1))+1000*uni)
    p3=smooth(q.sum(0)+650*p2)
    p4=smooth(q+400*p3)
    lm=np.log((.9*p4+.075*uni+.025/26)*26)
    return np.array(trie,dtype='i4'),lm.astype('f4')
def features(pt):
    trie,quad=models();s=np.empty((len(pt),5),dtype='f4')
    lib.rankp(len(pt),pt.shape[1],*ptr(pt,trie,quad,s))
    return s
def rank_matrix(s,ind):
    # Report various independent orderings, preserving good results even if
    # an error in the indicator, an unusual name, or short text hurts one.
    ws,mx,lg,lm,rep=s.T
    valid,weak=(ind[:,0]>0).astype(float),ind[:,1].clip(0,2)
    combo=ws+mx*.47+np.maximum(0,rep-12)*.65+lm*.35
    return dict(language=combo,indicator=combo+valid*7+weak*3,
        strict=combo+valid*1000+weak*3,words=ws+mx*.4,word=mx+.08*ws,repeat=rep+.13*combo,quad=lm+.15*ws)
def evaluate(w,ids,bs,sc,ct,ind,ref='B',keep=12,validate=True):
    pt=decipher(w,ct,ids,bs,ref)
    inds=testind(w,len(ct),ids,bs,ind,ref)
    feats=features(pt)
    if validate:
        for j in np.r_[0,len(ids)-1,np.nonzero(inds[:,0])[0][:2]]:
            j=int(j);p=plugs(bs[j]);id=int(ids[j])
            assert strpt(pt[j])==plain(w,id,p,ct,ref)
            matches=recover(w,id,p,len(ct),ind,ref)
            assert len(matches)==inds[j,0],(matches,inds[j],id,p)
            if matches:
                assert (display(inds[j,3]),display(inds[j,2]),0) in matches
    rows=[]
    for label,val in rank_matrix(feats,inds).items():
        top=np.argpartition(-val,min(len(ids)-1,keep))[:keep]
        for j in top:
            a,b,c,d=map(int,inds[j])
            rows.append(dict(label=label,val=round(float(val[j]),3),w=w,id=int(ids[j]),score=int(sc[j]),board=plugs(bs[j]),text=strpt(pt[j]),matches=a,lazy=b,win=display(c),ring=display(d),features=np.round(feats[j].astype(float),2).tolist()))
    return dict(rows=rows,count=len(ids),matches=int(np.sum(inds[:,0]>0)),lazy=int(np.sum(inds[:,1]>0)))
def review(tag,keep=12,top=8,force=False):
    d=ROOT/'results'/tag;params=json.loads((d/'settings.json').read_text());target=params['target']
    m=(messages().get(target) or json.loads((ROOT/'data/twin.json').read_text()).get(target) or json.loads((ROOT/'data/controls.json').read_text())[target])
    ct=params['ct'];ind=m['ind'];ref=params.get('ref','B')
    rv=d/'ranking';rv.mkdir(exist_ok=True)
    allrows=collections.defaultdict(list);n=cnt=matches=lazycount=0
    for f in sorted(d.glob('???.npz')):
        w=f.stem;dest=rv/(w+'.json')
        if dest.exists() and not force:r=json.loads(dest.read_text())
        else:
            z=np.load(f);r=evaluate(w,z['ids'],z['boards'],z['score'],ct,ind,ref,keep)
            dest.write_text(json.dumps(r))
        for x in r['rows']:allrows[x['label']].append(x)
        cnt+=1;n+=r['count'];matches+=r['matches'];lazycount+=r['lazy']
    lines=[f'{tag} {cnt} orders. Reviewed {n} retained candidates, {matches} distinct boards+paths with an indicator fit, {lazycount} with a flagged operator start. THESE ARE UNVERIFIED.']
    print(lines[0]);seen=set()
    for label,vals in allrows.items():
        lines.append('\n'+label)
        for rank,x in enumerate(sorted(vals,key=lambda x:-x['val'])[:max(100,top)]):
            line='{val:8.2f} {score:5} {w} {id:7} {ring} {win} {lazy:2} {text}  {board}'.format(**x)
            lines.append(line)
            if rank<top and x['text'] not in seen:
                print(label,line);seen.add(x['text'])
    (d/'review.txt').write_text('\n'.join(lines)+'\n')
def test():
    d=json.loads((ROOT/'data/controls.json').read_text());cnt=0
    for k,x in d.items():
        w=x['w'];ct=x['ct'];n=len(ct);id=index(w,x['ring'],x['st'],n)
        ids=np.array([id],dtype='i4');bs=np.array([board(x['plug'])],'u1')
        rows=evaluate(w,ids,bs,[0],ct,x['ind'])
        assert rows['rows'][0]['text']==x['pt']
        if x['derived']==x['st']:assert rows['matches']==1
        if k in ['AWTZK','ZNLZT','HXZKV','JBIYH','XIVFG','MVUEH','LYASO','GEHRG','KHLPT','ANERF','MYFRE']:
            print(k,x['pt'][:75],rows['rows'][0]['features'],rows['rows'][0]['val'])
        cnt+=1
    print(cnt,'native indicator and plaintext checks passed')
if __name__=='__main__':
    if len(sys.argv)==1:test()
    else:review(sys.argv[1],top=int(sys.argv[2]) if len(sys.argv)>2 else 5,force='force' in sys.argv)

