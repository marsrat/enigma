"""Day-key reuse tests. Evaluate every start as well as the indicated one.
Left settings, rings, wheels and plugboard all kept exactly as published.
"""
from rank import *
def keymap(w,ring,n):
    ix=np.arange(17576,dtype='i4')
    l,m,r=ix//676,ix//26%26,ix%26
    spec=np.zeros((26,26,3),'i4')
    for h,members in enumerate(schedules(n)[1]):
        for a,b,p,q in members:
            spec[(a+NOTCH[w[1]])%26,(b+NOTCH[w[2]])%26]=h,p,q
    h,p,q=spec[m,r].T;a,b,c=num(ring)
    return (h*17576+((l-a+p)%26)*676+((m-b+q)%26)*26+(r-c)%26).astype('i4')
def main():
    d=ROOT/'results/reuse';d.mkdir(exist_ok=True)
    keys=json.loads((ROOT/'data/historical_keys.json').read_text())
    source=messages()
    for k,v in json.loads((ROOT/'data/twin.json').read_text()).items():
        if isinstance(v,dict):source[k]=dict(ct=''.join(''.join(v['lines']).split()),ind=v['ind'])
    result=collections.defaultdict(list)
    for label,(w,ring,p) in sorted(keys.items()):
        bs=np.tile(np.array(board(p),'u1'),(17576,1))
        for t in 'EHSTQ RXPSB KLJBO LXACA BYQMZ FKQLZ XFEDT GKVWS EHTSQ HXZKV JBIYH PLDRV DEROP'.split():
            ct=source[t]['ct'];ind=source[t]['ind'];g,e=ind.split()
            win=crypt(w,ring,g,p,e);j=namecode(win)
            ids=keymap(w,ring,len(ct));texts=decipher(w,ct,ids,bs)
            for h in [0,3792,j,17575]:
                assert strpt(texts[h])==crypt(w,ring,display(h),p,ct)
            sc=features(texts)
            z=rank_matrix(sc,np.zeros((len(ids),4),'i4'))
            for title,s in z.items():
                if title in ['strict','indicator','words']:continue
                ix=np.r_[j,np.argpartition(-s,3)[:3]]
                for a in ix:
                    result[t].append((title,round(float(s[a]),2),int(j==a),label,w,ring,display(a),strpt(texts[a]),p))
        print(label,w,flush=True)
    for t,rows in result.items():
        lines=[];print(t)
        for tag in ['language','quad','repeat','word']:
            picks=sorted((r for r in rows if r[0]==tag),key=lambda r:-r[1])
            sels=[r for r in picks if r[2]]
            for x in (picks[0],sels[0]):
                if tag=='language':print(*x)
            lines.extend(' '.join(map(str,x)) for x in picks)
        (d/(t+'.txt')).write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
