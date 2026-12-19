"""Same rotor enumeration as search.py, biased plugboard proposals.
Most proposals aim to improve an observed 5-letter region. Rerank
all restarts on each rotor setting with a separate four-gram model.
"""
import search,qsearch,qgram
from search import *
def build_source(ct):
    mode=options.guide
    extent=(12 if mode&1024 else 8) if mode&128 else 5
    pos=[j+2 for j in range(len(ct)-extent+1) if '-' not in ct[j:j+extent]]
    assert pos and len(ct)<=255
    frag=(ROOT/'src/guided.cl').read_text()
    frag=frag.replace('// CIPHERTEXT',','.join(str(max(0,ABC.find(c))) for c in ct))
    frag=frag.replace('// POSITIONS',','.join(map(str,pos))).replace('// QUAD',qsearch.code(ct))
    src=(ROOT/'src/sa.cl').read_text()
    src=src.replace('inline int score(',frag+'\ninline int score(').replace('// SCORE',code(ct))
    needle='        int x=P(a), y=P(b);'
    assert src.count(needle)==1
    if mode:
        src=src.replace(needle,'        if(k&3)rng=guided(pb,rot,ng,rng,&a,&b);\n'+needle)
    if mode==22:src=src.replace('both && (rng&1)','both && (rng&3)')
    if options.quad!='none':
        src=src.replace('final[lid]=cur;','final[lid]=rescore(pb,rot,gng+18252);')
    return f'#define GM {mode}\n#define NS {len(pos)}\n'+src
class Guided(Engine):
    def __init__(self,ct,a,ng):
        device=next(d for p in cl.get_platforms() for d in p.get_devices() if d.type & cl.device_type.GPU)
        self.ctx=cl.Context([device]);self.q=cl.CommandQueue(self.ctx)
        self.a=a;self.ct=ct;self.n=n=len(ct);self.ng=ng
        self.table=schedules(n)[0]
        assert a.nt%a.reps==0
        expect=a.nt//a.reps*n*26+32*a.nt+18252*a.tl
        if expect>device.local_mem_size:raise ValueError(('shared',expect,device.local_mem_size))
        src=build_source(ct)
        opts=f'-DNT={a.nt} -DREPS={a.reps} -DLEN={n} -DTL={a.tl} -DTABLE='+('local' if a.tl else 'global')
        self.prog=cl.Program(self.ctx,src).build(options=opts)
        self.kr=self.prog.sa
        print(now(),device.name,'shared',self.kr.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE,device),
            'private',self.kr.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE,device),opts,flush=True)
        self.gng=self.ro(np.r_[ng,qtable] if options.quad!='none' else ng);self.paths=self.ro(self.table)
        self.buf=cl.Buffer(self.ctx,cl.mem_flags.WRITE_ONLY,a.batch*32)
        self.w=None
def run():
    global options,qtable
    p=argparse.ArgumentParser(add_help=False)
    p.add_argument('--guide',type=int,default=6,choices=[0,4,6,22,134,1030,1158,2052,2054,2182,3078,3206,4102,5126,5254])
    p.add_argument('--quad',default='q-.22-.36-.1-.24-.38-.38-25-.15')
    options,sys.argv[1:]=p.parse_known_args()
    a=arguments();a.guide=options.guide;a.quad=options.quad
    if options.quad!='none':
        qtable=qgram.table(options.quad)
        search.checkscore=lambda pt,ng:qgram.check(pt,qtable)
        a.qhash=hashlib.sha256(qtable.tobytes()).hexdigest()
    a.kernel=hashlib.sha256(build_source(a.ct or messages()[a.target]['ct']).encode()).hexdigest()
    search.Engine=Guided
    search.main(a)
if __name__=='__main__':run()
