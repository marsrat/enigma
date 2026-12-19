"""Screen for a second display after an attractive opening.
A test for damage or procedure mistakes, never a single-key decryption.
The transmitted body is unchanged. Compare the word-based and channel
scores of the suffix, keeping the hypothesized break visible.
"""
from rank import *
import peer,replay,hashlib
from wire import Wire,wire_metrics
def scan(tag,w,ring,start,pl,first,last,alg,inject=None):
    m=peer.lookup(tag);src=ct=m['ct'];g,e=m['ind'].split()
    assert external(w,ring,g,pl,e)==start
    literal=external(w,ring,start,pl,ct)
    assert literal==crypt(w,ring,start,pl,ct)
    if inject is not None:
        ct=ct[:first]+external(w,ring,inject,pl,literal[first:])
    out=dict(label=tag,order=w,ring=ring,indicator=m['ind'],start=start,plug=pl,literal=literal,
             original=src,input_body=ct,artificial_reset=inject,first=first,last=last,
             hypothesis='Reset after the indicated number of presses, same day key. Not an accepted decryption.',
             by_length=[],best={},claimed_solution=False)
    n=17576;bs=np.tile(np.array(board(pl),'u1'),(n,1))
    starts=np.arange(n,dtype='i4');rr=np.full(n,namecode(ring),'i4')
    counts=collections.defaultdict(list);cur=num(start)
    for j in range(1,last+1):
        cur=step(w,cur)
        if j<first:continue
        sub=ct[j:];k=len(sub);ids=peer.project(w,k,rr,starts)
        y=decipher(w,sub,ids,bs)
        base=namecode(letters(cur))
        assert strpt(y[base])==crypt(w,ring,start,pl,ct)[j:]
        scores=rank_matrix(features(y),np.zeros((n,4),'i4'))
        extra=wire_metrics(alg.apply_wire(w,'B',y,ids,bs))
        scores.update(extra);scores['combined']=scores['language']+.85*scores['adjusted']
        report=dict(after=j,expected_display=display(base),unique_paths=len(np.unique(ids)),top={})
        for key in ['combined','language','adjusted','word','quad','cover']:
            vals=scores[key];best=np.argpartition(-vals,8)[:8];best=best[np.argsort(-vals[best])]
            natural=int(np.sum(vals>vals[base]))+1
            rank_injected=int(np.sum(vals>vals[namecode(inject)]))+1 if inject is not None else None
            record=dict(natural_rank=natural,injected_rank=rank_injected,best=[])
            for ix in best[:4]:
                item=dict(after=j,score=round(float(vals[ix]),4),expected=display(base),tested=display(ix),raw=strpt(y[ix]))
                if not record['best']:
                    assert external(w,ring,item['tested'],pl,item['raw'])==sub
                    assert external(w,ring,item['tested'],pl,sub)==item['raw']
                record['best'].append(item)
                counts[key].append(item)
            report['top'][key]=record
        out['by_length'].append(report)
    for key,v in counts.items():out['best'][key]=sorted(v,key=lambda x:-x['score'])[:10]
    print(tag,w,ring,start,'tested',len(out['by_length'])*n,'maximum',out['best']['combined'][0],flush=True)
    return out
def main():
    out=ROOT/'results/discontinuity';out.mkdir(exist_ok=True);alg=Wire(4500,.19)
    m=json.loads((ROOT/'data/controls.json').read_text())['JBIYH']
    z=scan('JBIYH',m['w'],m['ring'],m['st'],m['plug'],13,13,alg,'XYP')
    assert z['by_length'][0]['top']['combined']['injected_rank']==1
    assert z['best']['combined'][0]['raw']==m['pt'][13:]
    (out/'control.json').write_text(json.dumps(z,indent=2))
    tests=[
        ('EHSTQ','431','UMK','HVB','CX DN EP FL GY HQ JR KU MZ OS',13,28,'AQTXPANZXDIVX'),
        ('EHSTQ','431','UMK','HVB','CX DN EP FL GY HQ JR KU MZ SW',13,28,'AQTXPANZXDIVX'),
        ('KLJBO','513','OEZ','ZFX','BL CR DX ES GK HJ IW NY OU VZ',13,27,''),
        ('KLJBO','421','ZQM','NOP','BL CI DF GN JP MV OR QW UX YZ',24,28,''),
        ('EHSTQ','243','SOX','RJL','AY BL CO DK EX FU IW JS MV NZ',14,26,'....KRAFTWAGEN'),
        ('KLJBO','235','OXS','TRE','AB CQ DE HK JO LX MW NP RS VZ',14,25,'WOISTTAGESMELDUNGFRAGE')]
    for i,(tag,w,r,s,p,a,b,guess) in enumerate(tests):
        dest=out/f'case{i}.json'
        if dest.exists():continue
        value=scan(tag,w,r,s,p,a,b,alg)
        reading=value['literal'];forced=''.join(x if y=='.' else y for x,y in zip(reading,guess))+reading[len(guess):]
        value['replay']=replay.check(tag,w,r,p,start=s,provided=forced if guess else None)
        if guess:
            assert not value['replay']['full_supplied_test_passed']
            print('Failed corrected reading',guess,value['replay']['disagreements'],flush=True)
        tmp=dest.with_suffix('.part');tmp.write_text(json.dumps(value,indent=1));tmp.replace(dest)
if __name__=='__main__':main()

