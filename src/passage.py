"""Retrospective screening of every restart from a jointlanes archive.
Compare a running corpus match to a separate general German four-letter
model. The first is a lookup among specific previous dispatches, including
errors; it gives no probability of correctness. It is independent of the
shortlisting. It overlaps in vocabulary with the other language reviews.
"""
from rank import *
import jsearch,compact,physical,peer,anchor,qgram,hashlib,argparse
from search import now
api=C.CDLL(str(ROOT/'build/passage.dll')).passage
api.argtypes=[i]*3+[v]*8;api.restype=i
MAXLEN=21
def corpus():
    seq=[]
    for m in json.loads((ROOT/'data/controls.json').read_text()).values():
        seq.extend(m['pt'].split('-'))
    seq.extend((ROOT/'data/fieldwords.txt').read_text().split())
    for row in (ROOT/'data/noise-pairs.txt').read_text().splitlines():
        if row.strip() and not row.startswith('#'):seq.extend(row.split()[2].split('.'))
    return [s for s in seq if len(s)>=5 and set(s)<=set(ABC)]
def models():
    docs=corpus()
    groups=[['']]
    for k in range(1,MAXLEN+1):
        groups.append(sorted({s[i:i+k] for s in docs for i in range(len(s)-k+1)}))
    enum={s:i for i,s in enumerate(x for g in groups for x in g)}
    assert len(enum)<1<<24
    jump=np.zeros((len(enum),26),'u4')
    for k,g in enumerate(groups):
        if k:
            oid=enum[g[0]];jump[oid:oid+len(g)]=jump[[enum[s[1:]] for s in g]]
        if k==MAXLEN:break
        after=groups[k+1]
        i=[enum[z[:-1]] for z in after];j=[ABC.index(z[-1]) for z in after]
        jump[i,j]=(np.arange(len(after),dtype='u4')+enum[after[0]])|((k+1)<<24)
    # General-language score with a 24 percent replacement mixture.
    # The corresponding conditional distribution discounts the first
    # three letters, which already appeared in preceding windows.
    p=qgram.corrupt(qgram.general(),.24)
    lm=np.round(128*np.log(26*p/p.sum(axis=3,keepdims=True))).astype('i2').ravel()
    return jump,lm,enum
def reference(text,table,lm):
    n=len(text);dp=[0];length=run=total=0;segments=[]
    for i in range(n):
        z=i+1;dp.append(dp[-1])
        hit=0
        for size in range(5,min(MAXLEN,z)+1):
            s=text[z-size:z]
            if s not in table:continue
            hit=size;dp[z]=max(dp[z],dp[z-size]+4*size-14)
        if hit>=6:
            run+=1
            if hit>=length:segments.append((hit,z-hit+1,text[z-hit:z]))
        length=max(hit,length)
        if z>=4 and '-' not in text[z-4:z]:
            a,b,c,d=num(text[z-4:z]);total+=int(lm[((a*26+b)*26+c)*26+d])
    return [length,dp[-1],run,total],segments
def scan(w,ref,ct,ids,packed,jump,lm):
    n=len(ct);s=schedules(n)[0];base=scrambler(w,ref)
    code=np.array([ABC.find(x) if x!='-' else 26 for x in ct],'u1')
    out=np.empty((*packed.shape,4),'i4')
    assert ids.dtype==np.dtype('i4') and len(ids)==len(packed) and packed.dtype==np.dtype('<u8')
    assert api(*packed.shape,n,*ptr(packed,ids,s,base,code,jump,lm,out))==0
    return out.reshape(-1,4)
def test():
    rng=np.random.default_rng(14419);jump,lm,table=models();checked=0
    for target in ['EHSTQ','KLJBO','JBIYH','AWTZK']:
        solved=json.loads((ROOT/'data/controls.json').read_text()).get(target)
        m=solved or messages()[target];ct=m['ct'];n=len(ct)
        for ref in 'BC':
            x=np.zeros((170,8,32),'u1')
            w=solved['w'] if solved else '234'
            ids=rng.integers(0,17576*len(schedules(n)[0]),size=len(x),dtype='i4')
            for row in x.reshape((-1,32)):
                count=int(rng.integers(6,11));row[30]=count
                row[4:30]=board(letters(rng.permutation(26)[:2*count]))
            if solved:
                ids[0]=index(w,solved['ring'],solved['st'],n)
                x[0,0,4:30]=board(solved['plug']);x[0,0,30]=10
            r=compact.pack(x);out=scan(w,ref,ct,ids,r,jump,lm)
            y=decipher(w,ct,ids.repeat(8),compact.unpack(r).reshape((-1,26)),ref)
            if solved and ref=='B':
                assert strpt(y[0])==solved['pt'] and out[0,0]==MAXLEN
                assert out[0,1]>out[1:,1].max()
            for j in range(0,len(y),5):
                text=strpt(y[j])
                assert reference(text,table,lm)[0]==out[j].tolist(),(text,out[j],reference(text,table,lm))
                checked+=1
    print('Checked',checked,'direct substring, four-gram and segmentation scores, including two known keys, dashes and reflectors B/C.',len(table),'states.')
def top(x,n):
    threshold=np.partition(x,len(x)-n)[len(x)-n]
    larger=np.flatnonzero(x>threshold);ties=np.flatnonzero(x==threshold)
    return np.r_[larger,ties[:n-len(larger)]]
def run(a):
    d=ROOT/'results'/a.tag;out=d/'passage';out.mkdir(exist_ok=True)
    cfg=json.loads((d/'settings.json').read_text());assert cfg['archive']
    ns=argparse.Namespace(**cfg);phys,nr=jsearch.enumerated(ns)
    r,starts=physical.physical(cfg,phys);st=starts.astype('i4')@np.array([676,26,1],'i4')
    jump,lm,table=models();meta={'matrix':hashlib.sha256(jump.tobytes()).hexdigest(),
      'lm':hashlib.sha256(lm.tobytes()).hexdigest(),'version':1,'max_length':MAXLEN}
    dest=out/'model.json'
    if dest.exists():assert json.loads(dest.read_text())==meta
    else:dest.write_text(json.dumps(meta,indent=2))
    ct=cfg['ct'];ref=cfg['ref'];n=len(ct);count=0
    pop=np.array([i.bit_count() for i in range(8192)],dtype='u1')
    end=dt.datetime.fromisoformat(a.until).timestamp()
    def one(w):
        t=time.time();packed=np.load(d/'terminal'/(w+'.npy'),mmap_mode='r');ids=peer.project(w,n,r,st)
        assert packed.shape==(len(phys),cfg['reps'])
        stats=np.zeros((4,11),'i8');candidates=collections.defaultdict(list)
        for offset in range(0,len(packed),60000):
            if time.time()>=end or (out/'STOP').exists():return
            sl=slice(offset,offset+60000);block=packed[sl];v=scan(w,ref,ct,ids[sl],block,jump,lm)
            arr=block.ravel();leads=(26-pop[arr&8191]-pop[(arr>>13)&8191])//2
            hs=(arr>>56).astype('u1')
            stats+=np.bincount(hs*11+leads,minlength=44).reshape(4,11)
            length,dp,hits,quad=v.T
            mixed=dp*85+length*34+hits*28+quad
            # Preserve different balances between long passages, a sequence
            # of smaller word fragments, and the general German baseline.
            vals=dict(long=length*100000+mixed,chain=dp*100000+quad+hits*180,
                      plain=quad,blend=mixed)
            exact=(hs==3)&(leads==10)
            for lab,val in vals.items():
                for prefix,x in [('any-',val),('ten-',np.where(exact,val,-2**30))]:
                    ix=top(x,min(15,len(x)))
                    for j in ix:
                        if x[j]<=-2**30:continue
                        a0,b=divmod(int(j),packed.shape[1])
                        candidates[prefix+lab].append((int(x[j]),offset+a0,b,v[j].tolist()))
        # Probe whether the best results ever reached the old shortlist.
        with np.load(d/(w+'.npz')) as z:
            kept=set((z['physical'].astype('i8')*256+z['lane']).tolist())
        obj=dict(order=w,counts=stats.tolist(),leaders={})
        for label,rows in candidates.items():
            seen=set();keep=[]
            for score,i,rep,idscores in sorted(rows,key=lambda x:-x[0]):
                b=compact.unpack(packed[i,rep:rep+1])[0]
                rec=(i,bytes(b))
                if rec in seen:continue
                seen.add(rec);p=plugs(b);s,ring=anchor.setting(phys[i],cfg['choices'])
                reading=plain(w,int(ids[i]),p,ct,ref)
                if not keep:
                    assert index(w,ring,s,n)==ids[i] and external(w,ring,s,p,reading,ref)==ct
                    g,e=cfg['ind'].split();dec=external(w,ring,g,p,e,ref)
                    assert sum(x==y for x,y in zip(dec,s))==(int(packed[i,rep])>>56)
                    if label.startswith('ten-'):assert dec==s and len(p.split())==10
                truth,phrases=reference(reading,table,lm);assert truth==idscores
                keep.append(dict(value=score,w=w,ring=ring,start=s,plug=p,raw=reading,
                   index=i,lane=rep,header=int(packed[i,rep])>>56,metrics=idscores,segments=phrases,
                   originally_selected=bool(256*int(phys[i])+rep in kept)))
                if len(keep)>=10:break
            obj['leaders'][label]=keep
        obj['seconds']=round(time.time()-t,2)
        print(now(),w,packed.size,int(stats[3,10]),obj['seconds'],obj['leaders']['ten-long'][0]['raw'],
              obj['leaders']['ten-blend'][0]['raw'],flush=True)
        return obj
    records=[]
    for f in sorted(d.glob('[1-5][1-5][1-5].npz')):
        dest=out/(f.stem+'.json')
        if not dest.is_file():
            if a.limit and count>=a.limit:break
            obj=one(f.stem)
            if obj is None:break
            tmp=dest.with_suffix('.part');tmp.write_text(json.dumps(obj,indent=1));tmp.replace(dest);count+=1
        records.append(json.loads(dest.read_text()))
    if not records:return
    counts=np.sum([v['counts'] for v in records],axis=0)
    summary=dict(orders=len(records),scored=int(counts.sum()),ten_header=int(counts[3,10]),counts=counts.tolist(),top={})
    print(a.tag,len(records),'orders',summary['scored'],'screened',summary['ten_header'],'strict',flush=True)
    for key in records[0]['leaders']:
        rows=sorted([b for v in records for b in v['leaders'][key]],key=lambda x:-x['value'])[:100]
        summary['top'][key]=rows
        for b in rows[:3]:print(key,b['metrics'],b['w'],b['ring'],b['start'],b['raw'],b['originally_selected'],flush=True)
    (out/'summary.json').write_text(json.dumps(summary,indent=1))
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        p=argparse.ArgumentParser();p.add_argument('tag');p.add_argument('--limit',type=int,default=0)
        p.add_argument('--until',default='2026-12-19T00:17:55+00:00')
        run(p.parse_args())

