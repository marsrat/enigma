"""Extract publicly released neighbouring keys, indicators and raw texts.
No target included. Keep garbles visible, distinguish starts published in the
table from inferred ones, and leave alternate copies in the original HTML."""
from machine import *
def gather():
    msgdir=ROOT/'sources'
    cts={}
    for filename in ['g-army-messages.html','g-army-july-1941.html']:
        src=(msgdir/filename).read_text(encoding='utf8')
        for m in re.finditer(r'^([A-Z]{5})[ \t]+([A-Z\- ]{5,}(?:\n[A-Z\- ]+(?=\n|<))*)',src,re.M):
            k=m[1];ct=''.join(m[2].split())
            if k in ('WRMKX','WEUWY','SOFGI','ALQFI') or k not in cts: cts[k]=ct
    keys={}
    texts={}
    for filename in ['e-keys-jun-oct-1941.html','e-keys-july-1941.html']:
        txt=(msgdir/filename).read_text(encoding='utf8')
        for h in re.split('Enigma keys for ',txt)[1:]:
            date=h.strip().split()[0]
            daykeys=re.findall(r'W/O\s+: ([1-5]{3})\s+Stecker : ([A-Z ]+)\s+Rings\s+: \(?([A-Z]{3})',h)
            if not daykeys:continue
            for j,(w,pl,ring) in enumerate(daykeys):
                keys[date+('' if not j else '_'+str(j))]=[w,ring,pl.strip()]
            for line in h.splitlines():
                mt=re.search(r'\b([A-Z]{5})\s+(.*)',line)
                if not mt:continue
                k=mt[1]
                xs=re.findall(r'\b[A-Z]{3}\b',mt[2])
                if len(xs)<3 or k not in cts:continue
                w,p,ring=daykeys[{'MVUEH':1,'SIPVX':2}.get(k,0)]
                p=p.strip()
                st=xs[-2] if len(xs)>=4 else xs[-1]
                if k=='SOFGI':st='OFF'
                if k=='LYASO':st='KFU'
                if k=='PLDRV':st='RTZ'
                ct=cts[k]
                if k=='CASBL':ct='-'*20+ct
                if k=='ZNLZT' and len(ct)==68:ct=ct[:29]+'-'+ct[29:]
                pt=crypt(w,ring,st,p,ct)
                texts[k]=dict(date=date,w=w,ring=ring,plug=p,ind=' '.join(xs[:2]),st=st,derived=crypt(w,ring,xs[0],p,xs[1]),ct=ct,pt=pt)
    return keys,texts
if __name__=='__main__':
    keys,texts=gather()
    for name,d in [('historical_keys',keys),('controls',texts)]:
        (ROOT/'data'/(name+'.json')).write_text(json.dumps(d,indent=2))
    for k,d in texts.items():print(d['date'],k,d['ind'],d['st'],d['derived'],d['pt'])
    print(len(keys),'keys',len(texts),'controls',sum(len(z['pt']) for z in texts.values()),'letters')
