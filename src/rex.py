import trial,argparse,sys
from trial import ROOT,C
p=argparse.ArgumentParser()
p.add_argument('tag');p.add_argument('models')
p.add_argument('--temps',type=int,nargs='+',default=[108,142])
p.add_argument('--modes',nargs='+',type=int,default=[1,2,5,21,261,277,129,2049])
p.add_argument('--n',type=int,default=52)
p.add_argument('--reps',type=int,default=64)
p.add_argument('--batch',type=int,default=16);p.add_argument('--steps',type=int,default=10500)
p.add_argument('--threads',type=int,default=3);p.add_argument('--seed',type=int,default=921679)
p.add_argument('--neg',type=int,default=0);p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
a=p.parse_args()
for mode in a.modes:
    batch=26 if mode&96 else 32 if mode&1024 else 8 if mode&512 else 16
    assert a.batch%batch==0 and a.reps%a.batch==0
    assert not (mode&96 and mode&2052)
f=C.CDLL(str(ROOT/'build/rex.dll')).replica
f.argtypes=trial.f.argtypes;f.restype=None;trial.f=f
trial.run(a)
