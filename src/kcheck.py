"""Audit KLJBO's attractive fragment as a deliberately unaccepted candidate.
Same effective cores specifically over slots 14..28. For each full schedule
the initial cores are fixed by the first row of that interval. Score no
letters outside the fragment while checking the plugboard ambiguity.
"""
from paths import *
def matching_paths(original,n,a,b):
    want=rows(original,n)[a:b];_,l,m,r=decode(want[0])
    for i,s in enumerate(schedules(n)[0]):
        z=int(s[a])
        j=i*17576+((l-z//16)%26*26+(m-z%16)%26)*26+(r-1-a)%26
        if np.array_equal(rows(j,n)[a:b],want):yield int(j)
def audit():
    k='KLJBO';msg=messages()[k];ct=msg['ct'];n=len(ct)
    w='231';g,e=msg['ind'].split();a=13;b=28
    paths=list(matching_paths(73797,n,a,b));assert 73797 in paths
    out={'target':k,'claim':False,'status':'Rejected as evidence for decryption. Four unknown ciphertext slots, no persuasive continuous reading, multiple boards.','source':msg,'reflector':'B','wheels':w,'same_segment_paths':paths,'hypothesis':'HOLT.........VERPFLEGUNGKLAM','tested':[]}
    for extra in ('BJ','BQ JW','BW JQ'):
        p=plugs(board('AG CD EO HN KZ LS RU VY '+('QW ' if extra=='BJ' else '')+extra))
        assert len(p.split())==10
        for j in paths:
            for ring,st,_ in recover(w,j,p,n,msg['ind']):
                raw=crypt(w,ring,st,p,ct)
                assert raw==plain(w,j,p,ct)==external(w,ring,st,p,ct)
                assert raw[a:b]=='VERPFLEGUNGELAM'
                assert external(w,ring,st,p,raw)==ct==crypt(w,ring,st,p,raw)
                assert e==external(w,ring,g,p,st)==crypt(w,ring,g,p,st)
                assert st==external(w,ring,g,p,e)==crypt(w,ring,g,p,e)
                hyp=out['hypothesis'];masked=''.join(y if x=='.' else x for x,y in zip(hyp,raw))+raw[len(hyp):]
                counter=external(w,ring,st,p,masked)
                wrong=[dict(slot=i,observed=x,required=y) for i,(x,y) in enumerate(zip(ct,counter),1) if x!=y]
                out['tested'].append(dict(normalized_id=j,ring=ring,start=st,plugs=p,raw=raw,mismatches_if_forced=wrong))
    print(len(paths),'full paths matching slots 14..28,',len(out['tested']),'board and indicator fits')
    for z in out['tested'][:12]:print(z)
    (ROOT/'results/k-ver/audit.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':audit()
