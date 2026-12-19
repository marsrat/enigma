"""Diagnostic tests of the KLJBO suffix and the two printed leads.
The original grid is immutable. Alternative placements and signatures
are conjectural and cannot establish an exact solution.
"""
from abend import *
from difflib import SequenceMatcher
import csv
def assessment(w,r,s,p):
    key=replay.check('KLJBO',w,r,p,start=s)
    q=key['raw_decryption'];end=CT[40:];solid=end.replace('-','')
    stem=TERM+'FSEQSARMKORPS'
    assert len(stem)==46 and len(solid)==7
    signatures=['XQUX','XQU','QU','QUX','XIBX','XIB','XQUX','QUAB','XABT','ABTQ','XQXX','XXQU']
    suggested=[]
    for sign in dict.fromkeys(signatures):
        phrase=stem+sign
        rx=external(w,r,s,p,phrase)
        assert crypt(w,r,s,p,phrase)==rx
        suggested.append(dict(conjecture=phrase,encoded=rx,length=len(rx),
            observed_mismatches=[i+1 for i,(x,y) in enumerate(zip(rx,CT)) if y!='-' and x!=y]))
    def shifted(t):
        msg=CT[:40]+t
        plain=crypt(w,r,s,p,msg)
        assert external(w,r,s,p,plain)==msg and external(w,r,s,p,msg)==plain
        return plain
    alternatives=[]
    for use in itertools.combinations(range(10),7):
        a=['-']*10
        for j,k in enumerate(use):a[k]=solid[j]
        alt=''.join(a);v=shifted(alt)
        assert v[:40]==q[:40]
        matches=sum(x==y for x,y in zip(v[40:],stem[40:]))
        alternatives.append(dict(last_ten_cipher=alt,last_ten_output=v[40:],known_MKORPS_matches=matches,
            holes=[i+41 for i,x in enumerate(alt) if x=='-'],is_original=alt==end))
    assert len(alternatives)==120 and sum(v['is_original'] for v in alternatives)==1
    alternatives.sort(key=lambda x:-x['known_MKORPS_matches'])
    c={}
    for i,z in enumerate(CT):
        if z!='-':continue
        v=crypt(w,r,s,p,CT[:i]+ABC[0])
        if i<len(stem):
            implied=external(w,r,s,p,stem)[i]
            c[i+1]=dict(conditional_plain=stem[i],conditional_cipher=implied)
    pure=crypt(w,r,s,p,CT[:40]+CT[41:])
    likely=stem[:43]
    ax=list(zip(q[:40],likely))
    print(w,r,s,'first 40',sum(x==y for x,y in ax),'of',sum(x!='-' for x,y in ax),'held tail',q[33:40],
        'max in MKORPS after moving gaps',alternatives[0]['known_MKORPS_matches'],'of 6',flush=True)
    other={}
    for tag in ['LXACA','RXPSB','EHSTQ']:
        m=messages()[tag];g,e=m['ind'].split()
        start=external(w,r,g,p,e);raw=external(w,r,start,p,m['ct'])
        assert crypt(w,r,start,p,raw)==m['ct']
        other[tag]=dict(ind=m['ind'],derived=start,raw=raw,warning='Cross-date sensitivity only')
    return dict(order=w,ring=r,start=s,plugs=p,original=key,proposed_stem=stem,observed_matches_first40=sum(x==y for x,y in ax),
        observed_first40=sum(x!='-' for x,y in ax),conjectural_holes=c,signature_guesses=suggested,
        gap_moves=alternatives,omit41_result=pure,cross_date_tests=other)
if __name__=='__main__':
    vals=[assessment(W,r,s,PL) for r,s in [('PJG','XVN'),('QVF','YHM')]]
    (OUT/'tail.json').write_text(json.dumps(dict(status='CONJECTURAL DIAGNOSTICS ONLY',results=vals),indent=1))
    with (OUT/'positions.csv').open('w',newline='') as fd:
        wr=csv.writer(fd);wr.writerow(['body_position','recorded_cipher','PJG_XVN_literal','QVF_YHM_literal',
            'unverified_test_up_to_position_43','PJG_implied_cipher','QVF_implied_cipher','note'])
        for i,c in enumerate(CT):
            condition=vals[0]['proposed_stem'][i] if i<43 else ''
            y=[v['signature_guesses'][0]['encoded'][i] if condition else '' for v in vals]
            msg='unread' if c=='-' else ('untested' if not condition else 'agree' if y[0]==y[1]==c else 'disagrees with conjecture')
            wr.writerow([i+1,c,*[v['original']['raw_decryption'][i] for v in vals],condition,*y,msg])
