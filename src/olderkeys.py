"""Additional reuse checks and provenance for ambiguous day sheets.
Run on the 2019 July PDF and latest HTML separately. Do not add any of
these key variants as certified indicator control examples.
"""
from reuse import *
from ledger import TARGETS
import pymupdf as pm
def main():
    out=ROOT/'results/olderkeys';out.mkdir(exist_ok=True)
    d=pm.open(ROOT/'sources/heeresgruppe-nord-july-1941.pdf');s=d[20].get_text()
    g='LMA';e='BJJ';w='314';r='AIV';p='AH CN DF EI KY MP OZ RU SW VX';st='GSR'
    assert ('B314   aiv   '+p) in s and 'LMA BJJ' in s and 'GSR' in s
    old='XNQAE'+''.join(s.split('FTNBK XNQAE ')[1].split('Enigma keys')[0].split())
    current=(ROOT/'sources/g-army-july-1941.html').read_text(encoding='utf8')
    ct='XNQAE'+''.join(current.split('FTNBK XNQAE ')[1].split('<')[0].split())
    assert len(old)==len(ct)==101
    hh=crypt(w,r,g,p,e);cc=crypt(w,r,g,p,st)
    assert hh==external(w,r,g,p,e) and cc==external(w,r,g,p,st)
    print('FTNBK is already solved. Identical order and board, published AIV GSR.')
    print('Reported header',g,e,'recovering',hh,'instead of',st,'which encrypts to',cc)
    ft=dict(ind=g+' '+e,w=w,ring=r,plug=p,st=st,from_header=hh,for_start=cc)
    for label,body in [('2019_pdf',old),('current_html',ct)]:
        pt=crypt(w,r,st,p,body);print(label,pt)
        assert external(w,r,st,p,pt)==body
        ft[label]=dict(ct=body,raw=pt)
    ft['differing_slots']=[i+1 for i,(a,b) in enumerate(zip(old,ct)) if a!=b]
    print('Ciphertexts differ at',ft['differing_slots'])
    j=index(w,r,st,len(ct));near=[]
    for clear in [g]+[g[:k]+a+g[k+1:] for k in range(3) for a in ABC if a!=g[k]]:
        found=recover(w,j,p,len(ct),clear+' '+e,errors=int(g==clear))
        for ring,start,dif in found:
            enc=crypt(w,ring,clear,p,start)
            assert sum(u!=v for u,v in zip(clear+enc,g+e))<=1
            assert crypt(w,ring,start,p,ct)==ft['current_html']['raw']
            near.append(dict(clear=clear,enc=enc,ring=ring,start=start))
    print('At most one header error, SAME effective body path only',near)
    ft['alternatives']=near
    (out/'control.json').write_text(json.dumps(ft,indent=1))
    keys=json.loads((ROOT/'data/historical_keys.json').read_text());a,b,c=keys['01.07.1941']
    extra=[('16_pdf',w,r,p)]+[('16_alias_'+v['ring'],w,v['ring'],p) for v in near]
    for v in ['SBV','BOV','GAV']:
        assert v in d[3].get_text(),v
        extra.append(('01_pdf_'+v,a,v,c))
    cases=messages();cases['FTNBK']=ft['current_html']|dict(ind=g+' '+e)
    for t in list(TARGETS)+['FTNBK']:
        m=cases[t];h,i=m['ind'].split();rows=[]
        for title,w,r,p in extra:
            raw=m['ct'];bs=np.tile(np.array(board(p),'u1'),(17576,1))
            win=crypt(w,r,h,p,i);k=namecode(win);idx=keymap(w,r,len(raw))
            text=decipher(w,raw,idx,bs);score=rank_matrix(features(text),np.zeros((len(idx),4),'i4'))
            for label in ['language','quad','word','repeat']:
                rank=score[label]
                for a in [k,*np.argpartition(-rank,3)[:3]]:
                    reading=strpt(text[a])
                    assert crypt(w,r,display(a),p,raw)==reading
                    if label=='language':assert external(w,r,display(a),p,reading)==raw
                    rows.append([label,round(float(rank[a]),3),title,w,r,display(a),int(k==a),reading,p])
        rows.sort(key=lambda a:-a[1])
        (out/(t+'.json')).write_text(json.dumps(rows,indent=1))
        best=next(v for v in rows if v[0]=='language')
        print(t,17576*len(extra),'tested',best[1:8],flush=True)
        if t=='FTNBK':assert best[7]==ft['current_html']['raw']
if __name__=='__main__':main()

