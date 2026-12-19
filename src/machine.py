"""Transparent reference for the 3-wheel German Service Enigma.
Use letters or compact digits, slow to fast, displays BEFORE stepping.
A dash is an erasure; it consumes one press. No implicit 'corrections'.
"""
from itertools import permutations, product
from pathlib import Path
import re, json, argparse
ROOT = Path(__file__).resolve().parents[1]
ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZ"
ORDERS = [''.join(i) for i in permutations('12345',3)]
def num(s):return [ABC.index(c) for c in s]
def letters(A):return ''.join(ABC[int(i)%26] for i in A)
WIRES = dict(zip('12345BC',map(num,[
'EKMFLGDQVZNTOWYHXUSPAIBRCJ','AJDKSIRUXBLHWTMCQGZNPYFVOE',
'BDFHJLCPRTXVZNYEIWGAKMUSQO','ESOVPZJAYQUIRHXLNFTGKDCMWB',
'VZBRGITYUPSDNHLXAWMJQOFECK','YRUHQSLDPXNGOKMIEBFZCWVJAT',
'FVPJIAOYEDRZXWGCTKUQSBNMHL'])))
REV={k:[w.index(i) for i in range(26)] for k,w in WIRES.items()}
NOTCH=dict(zip("12345",num("QEVJZ")))
def board(p):
    ps=''.join(p.split())
    assert len(ps)%2==0 and len(set(ps))==len(ps)
    it=iter(num(ps))
    b=list(range(26))
    for x,y in zip(it,it): b[x]=y;b[y]=x
    return b
def plugs(arr):
    return ' '.join(ABC[i]+ABC[int(j)] for i,j in enumerate(arr) if i<j)
def step(w,pos):
    l,m,r=pos
    turn=m==NOTCH[w[1]]
    return ((l+turn)%26,(m+(turn or r==NOTCH[w[2]]))%26,(r+1)%26)
def path(wo,ring,start,n):
    pos=num(start);r=num(ring)
    for i in range(n):
        pos=step(wo,pos)
        yield tuple((a-b)%26 for a,b in zip(pos,r))
def crypt(wo,ring,start,plug,text,ref='B'):
    assert wo in ORDERS and len(ring)==len(start)==3
    b=board(plug);out=[]
    for c,z in zip(text,path(wo,ring,start,len(text))):
        if c=='-':out.append('-');continue
        x=b[ABC.index(c)]
        for k,o in reversed(list(zip(wo,z))):x=(WIRES[k][(x+o)%26]-o)%26
        x=WIRES[ref][x]
        for k,o in zip(wo,z):x=(REV[k][(x+o)%26]-o)%26
        out.append(ABC[b[x]])
    return ''.join(out)
def external(wo,ring,start,plug,text,ref='B'):
    from enigma.machine import EnigmaMachine
    roman=['','I','II','III','IV','V']
    m=EnigmaMachine.from_key_sheet(rotors=' '.join(roman[int(k)] for k in wo),
        reflector=ref,ring_settings=num(ring),plugboard_settings=plug)
    m.set_display(start)
    return ''.join(m.key_press(c) if c!='-' else (m.key_press('A') and '-') for c in text)
def extract():
    docs=[(ROOT/'sources'/n).read_text(encoding='utf-8') for n in
          ('g-army-messages.html','g-army-july-1941.html','ultimate-enigma.html')]
    catalog={'EHSTQ':('EFT BEU',52),'RXPSB':('ZDN QMF',107),'KLJBO':('RGN KUI',50),
             'LXACA':('OGD PKN',20),'BYQMZ':('MGS TPL',167),'FKQLZ':('RTA SDP',107),
             'XFEDT':('LMO DSV',97),'JBIYH':('BSB NTK',55),'HXZKV':('SDG EKN',38),
             'PLDRV':('ZKT FLP',210),'DEROP':('AIK SUD',None),'MVUEH':('GTA KCI',82),
             'QTXMA':('LDP WRX',155),'SZAEJ':('GAR PLD',51)}
    data={}
    for k,(ind,n) in catalog.items():
        for f in docs:
            mat=re.search('^'+k+r'[ \t]+([A-Z \t\-]+(?:\n[A-Z \t\-]+(?=\n|<))*)',f,re.M)
            if not mat:continue
            ct=''.join(mat[1].split())
            if n:assert len(ct)==n,(k,len(ct),ct)
            data[k]=dict(ind=ind,ct=ct,n=len(ct),holes=[i+1 for i,c in enumerate(ct) if c=='-'])
            break
        else:raise KeyError(k)
    (ROOT/'data/messages.json').write_text(json.dumps(data,indent=2)+'\n')
    return data
def messages():return json.loads((ROOT/'data/messages.json').read_text())
def selftest():
    data=extract()
    for k in data: print(k,data[k]['n'],data[k]['holes'])
    assert crypt('123','AAA','AAA','','AAAAA')=='BDZGO'
    assert crypt('123','AAA','AAA','','HELLOWORLD')=='ILBDAAMTAZ'
    assert list(map(letters,path('321','AAA','ADQ',3)))==['AER','BFS','BFT']
    import random
    rng=random.Random(123)
    for w in ORDERS:
        for ref in 'BC':
            ring,st=[''.join(rng.choices(ABC,k=3)) for i in range(2)]
            p=plugs(board(''.join(rng.sample(ABC,20))))
            text=''.join(rng.choices(ABC,k=750))
            ct=crypt(w,ring,st,p,text,ref)
            assert external(w,ring,st,p,ct,ref)==text
    for key,w,r,p,start in [
        ('JBIYH','541','EXT','AU BI CY ET FL HK MP NR OX QV','TZU'),
        ('DEROP','354','WHJ','BI CW EQ FX HZ JN KY MT OV PR','WER'),
        ('HXZKV','352','RGP','AV BG CH EN FU KO MS PX RY TW','LTA')]:
        m=data[key];a,b=m['ind'].split()
        assert start==crypt(w,r,a,p,b)==external(w,r,a,p,b)
        pt=crypt(w,r,start,p,m['ct'])
        assert external(w,r,start,p,pt)==m['ct']
        print(key,start,pt)
        if key=='JBIYH':assert pt=='WEGENFXRNVJREQSTOERUNGTABESMELDUNGSOFORTDURQFUNKHQERHER'
    print('All reference tests passed.')
if __name__=='__main__':
    import sys
    if len(sys.argv)==1:selftest()
    else:
        k,w,r,p=sys.argv[1:5]
        ref=sys.argv[5] if len(sys.argv)>5 else 'B'
        m=messages()[k];a,b=m['ind'].split()
        s=crypt(w,r,a,p,b,ref)
        pt=crypt(w,r,s,p,m['ct'],ref)
        print(k,ref,w,r,p,a,b,'=>',s)
        print('CT',m['ct']);print('PT',pt)
        assert external(w,r,a,p,s,ref)==b and external(w,r,s,p,pt,ref)==m['ct']
        print('Independent py-enigma replay passed. Erasures:',m['holes'])
