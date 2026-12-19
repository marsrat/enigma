"""A covering design for long guesses, with an inexpensive certificate.
Rows specify start, number of groups, number used, proposed text.
All group choices are tested. If there are G groups, at most G-K
extra substitutions can hit at most G-K groups. At least K groups
are therefore intact. No probabilistic coverage assumptions.
"""
from covers import *
import scatter
def grouped(ct,lines,seed,tries,edges):
    rng=random.Random(seed);buckets=[];families=[]
    for line in lines:
        if line.startswith('#') or not line.strip():continue
        start,g,k,hyp=line.split();o=int(start)-1;g=int(g);k=int(k);n=len(hyp)
        assert 0<=o<=len(ct)-n and 1<=k<=g and set(hyp)<=set(ABC+'.')
        sub=ct[o:o+n];known=[i for i in range(n) if hyp[i] in ABC and sub[i] in ABC]
        pos=[i for i in known if hyp[i]!=sub[i]]
        worst=sum(sorted(len(pos[j::g]) for j in range(g))[:k]);assert worst>=edges
        err=g-k;forced=len(known)-len(pos)
        best=None;opt=None
        for trial in range(7):
            rng.shuffle(pos);parts=[sorted(pos[j::g]) for j in range(g)]
            batch=[];value=0
            for pick in combinations(range(g),k):
                ix=sorted(i for j in pick for i in parts[j])
                mask=''.join(hyp[i] if i in ix else '.' for i in range(n))
                ed,_,lp=compile_menu(sub,mask,0);assert len(ed)==len(ix)
                value+=len(lp) if len(lp) else 55
                batch.append(dict(at=o+1,k=n,ct=sub,crib=mask,edges=len(ed),loop=len(lp),hyp=hyp,
                                  known=len(known),needed=len(pos)-err,groups=pick))
            if best is None or value<best:best=value;opt=(batch,parts)
        b,p=opt;assert sorted(i for part in p for i in part)==sorted(pos)
        assert len(b)==math.comb(g,k)
        picks={t['groups'] for t in b}
        for bad in combinations(range(g),err):
            assert tuple(j for j in range(g) if j not in bad) in picks
        families.append(dict(guess=hyp,at=o+1,n=len(known),clash=forced,menus=len(b),
            partition=p,k=k,extra_errors=err,max_total=forced+err,
            covered_maximal=math.comb(len(pos),err),needed=len(pos)-err))
        rng.shuffle(b);buckets.append(b)
    tasks=[]
    while any(buckets):
        for b in buckets:
            if b:tasks.append(b.pop())
    return tasks,families
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('target');p.add_argument('tag');p.add_argument('file')
    p.add_argument('--seed',type=int,default=22061725);p.add_argument('--edges',type=int,default=14)
    p.add_argument('--plan',action='store_true');p.add_argument('--threads',type=int,default=3)
    p.add_argument('--ref',default='B');p.add_argument('--orders',default='ALL');p.add_argument('--cap',type=int,default=100000)
    p.add_argument('--until',default='2026-12-19T00:13:00+00:00')
    a=p.parse_args();a.tries='partition-v1';scatter.candidates=grouped;scatter.go(a)
