"""Why a very specific fragment of KLJBO is insufficient for identification.

Compare the K4 find against every path admitting the exact same phrase at
slots 2-13. Recover all indicator-valid physical aliases. Explore a local
phase change after this fragment. Keep the alignment hypothesis separate
from literal decryptions. Run after k-road3.
"""
from rank import *
import cribs,lines,anchor,itertools
def aliases(d):
    cfg=json.loads((d/'plan.json').read_text());form=cfg['tasks'][0];ct=cfg['ct'];n=len(ct)
    assert cfg['ref']=='B' and len(cfg['tasks'])==1 and form['at']==2 and form['crib']=='ROLLBAHNDREI'
    all=partial=good=0;out=[];hist=collections.Counter()
    settings=json.loads((ROOT/'results/k4/settings.json').read_text())
    with np.load(d/'000000.npz') as z:
        for w in z.files:
            a=z[w];partial+=len(a)
            for loc,b in cribs.expand(a):
                for ix,ids in cribs.lift(loc,n,12,1):
                    bs=b[ix];all+=len(ids)
                    q=testind(w,n,ids,bs,cfg['ind'],'B')
                    ok=q[:,0]>0;good+=int(ok.sum())
                    if not ok.any():continue
                    pts=decipher(w,ct,ids[ok],bs[ok]);masked=pts.copy();masked[:,1:13]=26
                    scores=rank_matrix(features(masked),q[ok])
                    for j,(pathid,b0,x,y) in enumerate(zip(ids[ok],bs[ok],q[ok],pts)):
                        p=plugs(b0);raw=strpt(y);assert raw[1:13]=='ROLLBAHNDREI'
                        matches=recover(w,int(pathid),p,n,cfg['ind'])
                        assert len(matches)==x[0]
                        for r,s,_ in matches:
                            g,enc=cfg['ind'].split()
                            assert crypt(w,r,g,p,enc)==s
                            assert raw==crypt(w,r,s,p,ct)
                            assert index(w,r,s,n)==int(pathid)
                            ring=not set(r)&set(settings['banned']) and len(set(r))==3
                            move=lines.delta(s);mirror=move==(-3,1);shape=lines.shape(s)
                            whitelisted=s in settings['choices']
                            for label,cond in [('ring',ring),('straight',shape),('mirror',mirror),('K4start',whitelisted),
                                ('K4grid',ring and whitelisted),('grid-mirror',ring and mirror)]:
                                if cond:hist[label]+=1
                            out.append(dict(w=w,ring=r,start=s,plugs=p,id=int(pathid),raw=raw,word_omitted=round(float(scores['language'][j]),4),
                                  in_grid=ring and whitelisted,shape=shape,mirror=mirror))
    out.sort(key=lambda x:-x['word_omitted'])
    stats=dict(local=partial,expanded=all,paths_with_header=good,all_realizations=len(out),counts=dict(hist))
    print(stats,flush=True)
    for v in out[:3]:print(v,flush=True)
    return out,stats
def shifts(rec,ct):
    w=rec['w'];ring=rec['ring'];st=rec['start'];p=rec['plugs'];n=len(ct);b=np.array(board(p))
    # Offset is in presses, not a replacement character. At most one interval.
    tab=scrambler(w)[rows(index(w,ring,st,n+10),n+10)]
    codes=b[num(ct.replace('-','A'))]
    pts=[];params=[]
    base=np.arange(n)
    def push(order,note):
        y=b[tab[order,codes]]
        y[np.array(list(ct))=='-']=26
        pts.append(y);params.append(note)
    push(base,dict(mode='literal'))
    # A one-way phase change (interval ending at the last slot), or an
    # interval of letters out of phase before returning to the original.
    for k in [1,-1,2,-2,3,-3,4,-4,5,-5,6,-6,7,-7,8,-8,9,-9,10,-10]:
        for i in range(13,n):
            for j in range(i+1,n+1):
                z=base.copy();z[i:j]+=k
                push(z,dict(mode='offset',offset=k,first=i+1,last=j))
    # Two complete groups exchanged. Also test all permutations of the last five groups.
    for g,h in itertools.combinations(range(3,10),2):
        z=base.copy().reshape(-1,5);z[[g,h]]=z[[h,g]]
        push(z.ravel(),dict(mode='exchange',groups=[g+1,h+1]))
    for tail in itertools.permutations(range(5,10)):
        if tail==tuple(range(5,10)):continue
        z=base.copy().reshape(-1,5);z[5:]=z[list(tail)]
        push(z.ravel(),dict(mode='permute',press_groups=[k+1 for k in tail]))
    y=np.array(pts,'u1')
    assert strpt(y[0])==rec['raw']==external(w,ring,st,p,ct)
    assert external(w,ring,st,p,strpt(y[0]))==ct
    for k in [1,2,7,36,37,74,452,561,1480,2335,9000,12100]:
        a=params[k];start=a['first']-1;stop=a['last'];offset=a['offset']
        segment=ct[start:stop]
        z=external(w,ring,st,p,'-'*(start+offset)+segment)
        assert strpt(y[k,start:stop])==z[start+offset:]
    masked=y.copy();masked[:,1:13]=26
    vals=rank_matrix(features(masked),np.zeros((len(y),4),'i4'))['language']
    result={}
    for label in ['literal','offset','exchange','permute','single']:
        sub=[j for j,q in enumerate(params) if q['mode']==label or (label=='single' and q.get('last')==n)]
        winners=[];seen=set()
        for i in sorted(sub,key=lambda x:-vals[x]):
            text=strpt(y[i])
            if text in seen:continue
            seen.add(text);winners.append(dict(raw=text,score=round(float(vals[i]),3),**params[i]))
            if len(winners)==20:break
        result[label]=dict(count=len(sub),top=winners)
        print(label,len(sub),winners[0],flush=True)
    return result
if __name__=='__main__':
    d=ROOT/'results/k-road3';matches,stats=aliases(d)
    hit=next(v for v in matches if v['w']=='513' and v['ring']=='OEZ' and v['start']=='ZFX' and v['plugs']=='BL CR DX ES GK HJ IW NY OU VZ')
    assert lines.delta('RGN')==(3,1) and lines.delta(hit['start'])==(-3,1)
    m=messages()['KLJBO'];assert external('513','OEZ','RGN',hit['plugs'],'KUI')=='ZFX'
    stats['target']='KLJBO';stats['verified_solution']=False;stats['observed']=m
    stats['winner']=hit;stats['alternatives']=shifts(hit,m['ct'])
    stats['note']='Post-selection matches. The fragment is also present in the ranking corpus. No acceptance of the reading.'
    (d/'alignment.json').write_text(json.dumps(stats,indent=2))
    with (d/'aliases.jsonl').open('w') as f:
        for row in matches:f.write(json.dumps(row)+'\n')

