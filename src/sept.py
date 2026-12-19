"""Transcribe the September regular-net comparison keys in Appendix D,
Sullivan & Weierud (2005). Apply *as a control*, irrespective of the
uncertain system or network of the three September cases.
"""
from reuse import *
import pymupdf
def appendix():
    w={'I':'1','II':'2','III':'3','IV':'4','V':'5'}
    with pymupdf.open(ROOT/'sources/bgac.pdf') as doc:
        s=doc[33].get_text().split('Kenngruppen49')[1].split('Figure 19')[0]
    out={}
    for row in re.split(r'\n(?=\d\d\n)',s):
        tokens=row.split()
        if not tokens or '(unbroken)' in tokens[1]:continue
        day=int(tokens[0]);order=''.join(w[a] for a in tokens[1:4]);ring=tokens[4];p=' '.join(tokens[5:15])
        assert order in ORDERS and len(ring)==3 and len(plugs(board(p)))==29
        out[day]=[order,ring,p]
    assert len(out)==25 and out[30][:2]==['132','ANX']
    (ROOT/'data/sept-appendix.json').write_text(json.dumps(out,indent=1))
    return out
def survey():
    sept=appendix();known=json.loads((ROOT/'data/historical_keys.json').read_text())
    keys={int(k[:2]):v for k,v in known.items() if k[3:5]=='09'}
    keys.update(sept)
    print('Sept keys',len(keys),'missing',sorted(set(range(1,31))-set(keys)))
    for name,table in [('Sept',keys),('July',{int(k[:2]):v for k,v in known.items() if k[3:5]=='07' and '_' not in k})]:
        print(name)
        for i in sorted(table):
            if i+1 not in table:continue
            a,b,c=table[i];d,e,f=table[i+1]
            print(f'{i:02d}',a,b,'to',d,e,'slots',sum(l==r for l,r in zip(a,d)),'overlap rings',''.join(sorted(set(b)&set(e))) or '-','leads',' '.join(sorted(set(c.split())&set(f.split()))) or '-')
    return sept
def reuse():
    keys=survey()
    d=ROOT/'results/reuse-sept';d.mkdir(exist_ok=True)
    for k in 'EHSTQ RXPSB KLJBO LXACA BYQMZ FKQLZ XFEDT'.split():
        m=messages()[k];ct=m['ct'];g,c=m['ind'].split();out=[]
        for day,(w,rg,p) in sorted(keys.items()):
            j=namecode(crypt(w,rg,g,p,c))
            bs=np.tile(np.array(board(p),'u1'),(17576,1))
            ids=keymap(w,rg,len(ct));pts=decipher(w,ct,ids,bs)
            f=features(pts);z=rank_matrix(f,np.zeros((len(ids),4),'i4'))
            for label in ['language','word','quad','repeat']:
                sc=z[label]
                for ix in dict.fromkeys([j,int(sc.argmax())]):
                    pt=strpt(pts[ix])
                    assert crypt(w,rg,display(ix),p,ct)==pt
                    if ix==j:assert external(w,rg,display(ix),p,pt)==ct
                    out.append((label,round(float(sc[ix]),2),int(ix==j),day,w,rg,display(ix),pt,p))
        out.sort(key=lambda x:(x[0],-x[1]))
        (d/(k+'.txt')).write_text('\n'.join(' '.join(map(str,r)) for r in out)+'\n')
        print(k,'all',*out[0][1:-1]);print(k,'indicator',*(next(r for r in out if r[2]))[1:-1])
if __name__=='__main__':reuse()
