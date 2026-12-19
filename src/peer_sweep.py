"""Pre-declared comparisons. See peer.py for method."""
from peer import *
pairs={
    'twin1':['GKVWS','EHSTQ'],'twin2':['EHTSQ','EHSTQ'],
    'e1':['EHTSQ','GKVWS'],'e2':['EHTSQ','GKVWS'],
    'by1':['FKQLZ','XFEDT'],'fk1':['XFEDT','BYQMZ'],'xf1':['FKQLZ','BYQMZ'],
    'r1':['HXZKV','WRMKX','LYASO'],'k1':['LXACA','XTMSY','DEROP']}
for tag in sys.argv[1:] or list(pairs):
    if time.time()>=dt.datetime.fromisoformat('2026-12-19T00:18:15+00:00').timestamp():break
    print(dt.datetime.now(dt.timezone.utc),tag,flush=True)
    run(argparse.Namespace(tag=tag,targets=pairs[tag],show=1))

