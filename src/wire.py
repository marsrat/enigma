"""Re-rank raw results using calibrated Morse and typing confusion.
No plaintext changes or imputed ciphertext in the results. Word labels
in the last column are diagnostics only. See noise.py for approximations.
"""
from lex import *
import noise
scorewire=C.CDLL(str(ROOT/'build/wire.dll')).wire_score
scorewire.restype=None
scorewire.argtypes=[C.c_int,C.c_int]+[C.c_void_p]*11+[C.c_float,C.c_float,C.c_void_p,C.c_void_p]
class Wire(Lex):
    def __init__(self,cap,err):
        super().__init__(cap,err)
        w=json.loads((ROOT/'results/noise/channels.json').read_text())['summary']['weights']
        A=B=np.zeros((26,26))
        for k,matrix in noise.matrices.items():
            if k.startswith('plain'):B=B+w[k]*matrix
            else:A=A+w[k]*matrix
        self.channel=np.ascontiguousarray(np.log(np.maximum(1e-12,A.T[:,None,:,None]+B.T[None,:,None,:])),dtype='f4')
        self.coef=np.array([w[k] for k in noise.matrices])
        assert self.channel.shape==(26,)*4 and self.channel.flags.c_contiguous
    def apply_wire(self,w,ref,pts,ids,bs,links=False,off=False):
        n=pts.shape[1];ids=np.ascontiguousarray(ids,dtype='i4')
        assert pts.dtype==bs.dtype==np.uint8 and bs.flags.c_contiguous and pts.flags.c_contiguous
        assert len(ids)==len(pts)==len(bs) and bs.shape[1]==26 and n<=256
        prog=schedules(n)[0];base=scrambler(w,ref)
        assert np.min(ids)>=0 and np.max(ids)<len(prog)*17576
        out=np.empty((len(ids),10),'f4');tr=np.empty_like(pts,dtype='i4') if links else None
        channel=np.zeros_like(self.channel) if off else self.channel
        scorewire(*pts.shape,*ptr(pts,ids,bs,prog,base,*self.args,channel),self.ok,self.bad,
                  out.ctypes.data,tr.ctypes.data if links else None)
        return (out,tr) if links else out
def test_wire(alg):
    rng=np.random.default_rng(732311)
    checked=0;diffs=0
    for n in [20,50,52,107,109,174,228]:
        for ref in ['B','C']:
            w=rng.choice(ORDERS)
            arr=rng.integers(0,27,(36,n),dtype='u1')
            ids=rng.integers(0,len(schedules(n)[0])*17576,len(arr),dtype='i4')
            boards=np.array([board(letters(rng.permutation(26)[:20])) for _ in ids],'u1')
            for x in arr:
                for i in range(0,n-15,28):
                    x[i:i+15]=num('TAGESMELDUNGFUE')
                    x[i+rng.integers(2,12)]=rng.integers(0,27)
            off=alg.apply_wire(w,ref,arr,ids,boards,off=True)
            assert np.allclose(alg.apply(arr),off[:,:8],atol=.002)
            a,h=alg.apply_wire(w,ref,arr,ids,boards,True)
            for x,j,p,z,t in zip(arr,ids,boards,a,h):
                orig=strpt(x);pred=list(orig)
                for i,wi in enumerate(t):
                    if wi<0:continue
                    for j2,c in enumerate(alg.words[wi],i):
                        if orig[j2]!='-':pred[j2]=c
                enc1=plain(w,j,plugs(p),orig,ref)
                enc2=plain(w,j,plugs(p),''.join(pred),ref)
                gain=0;mis=0
                for req,obs,u,v in zip(enc2,enc1,pred,orig):
                    if req!=obs:
                        gain+=math.log(float(alg.coef@noise.row(req,obs,u,v)))
                        mis+=1
                assert abs(gain-z[8])<.001 and mis==z[6],(w,j,z,gain,mis)
                checked+=1;diffs+=mis
    print('Wire cross checks',checked,'raw paths and',diffs,'individual proposed substitutions')
    for k in 'JBIYH TUGFI AWTZK NZGRZ WRMKX SIPVX HXZKV'.split():
        m=json.loads((ROOT/'data/controls.json').read_text())[k]
        w=m['w'];n=len(m['ct']);ix=index(w,m['ring'],m['st'],n)
        bs=np.array([board(m['plug'])],'u1');x=np.array([[ABC.find(c)%27 for c in m['pt']]],'u1')
        a,h=alg.apply_wire(w,'B',x,[ix],bs,True)
        print(k,a[0].round(2),strpt(x[0]),alg.explain(x[0],h[0]))
def wire_metrics(f):
    l,b,g,m,c,h,d,z,e,a=f.T
    return dict(likelihood=l,adjusted=l-.60*b+.22*m,extended=l-.69*a-.12*b+.15*h,
                plausible=l+.9*e-.27*b,cover=h+.23*g-.39*d+.16*l+.2*e)
def scan_wire(folder,out,cfg,file,alg,args,end):
    start=time.time();w=file.stem;ref=cfg.get('ref','B');ct=cfg['ct'];ind=lookup(cfg['target'])['ind']
    with np.load(file) as z:
        ids=z['ids'];bs=z['boards'];sc=z['score'];pts=z['text'] if 'text' in z else None
        phys=z['physical'] if 'physical' in z else None
        gaps=z['gaps'] if 'gaps' in z else None
    keep=collections.defaultdict(list);total=0
    for x in range(0,len(ids),args.chunk):
        if time.time()>end or (out/'STOP').exists():return
        sl=slice(x,x+args.chunk);p=bs[sl];idx=ids[sl]
        if phys is None:
            n=pts.shape[1] if pts is not None else len(ct)
            hdr=testind(w,n,idx,p,ind,ref);ok=hdr[:,0]>0
        else:ok=sc[sl]>=300000
        if args.ten:ok&=(p>np.arange(26)).sum(1)==10
        j=np.flatnonzero(ok if not args.loose else (p>np.arange(26)).sum(1)==10)
        if not len(j):continue
        total+=len(j);t=pts[x+j] if pts is not None else decipher(w,ct,idx[j],p[j],ref)
        mat,trace=alg.apply_wire(w,ref,t,idx[j],p[j],True)
        for lab,scores in wire_metrics(mat).items():
            n=min(len(scores),8)
            for i in np.argpartition(-scores,n-1)[:n]:
                k=int(j[i]);ix=int(idx[k]);lead=plugs(p[k])
                if phys is None:st,r=display(hdr[k,2]),display(hdr[k,3])
                else:st,r=setting(phys[x+k],cfg['choices'])
                rec=(round(float(scores[i]),3),w,ix,r,st,x+k,strpt(t[i]),lead,
                     mat[i].round(2).astype(float).round(2).tolist(),
                     bool(ok[k]),gaps[x+k].tolist() if gaps is not None else [],
                     alg.explain(t[i],trace[i]))
                keep[lab].append(rec)
    v=dict(count=len(ids),used=total,leaders={k:sorted(rows,reverse=True)[:8] for k,rows in keep.items()})
    (out/(w+'.part')).write_text(json.dumps(v));(out/(w+'.part')).replace(out/(w+'.json'))
    print(now(),folder.name,w,len(ids),total,round(time.time()-start,3),flush=True)
def summarize_wire(out):
    count=used=orders=0;keep=collections.defaultdict(list)
    for f in sorted(out.glob('???.json')):
        row=json.loads(f.read_text());count+=row['count'];used+=row['used'];orders+=1
        for k,v in row['leaders'].items():keep[k]+=v
    lines=[f'{out.parent.name} {orders} orders {count} loaded {used} scored',
        'metric score order path ring start row ACTUAL_RAW board [lex,cond,net,peak,tokens,hits,miss,bg,noise,maxselected] headerOK extraGaps | DICTIONARY HYPOTHESIS ONLY']
    print(lines[0]);seen=set()
    for lab in sorted(keep):
        for i,v in enumerate(sorted(keep[lab],reverse=True)[:50]):
            lines.append(lab+' '+' '.join(map(str,v[:-1]))+' | '+v[-1])
            if i<4 and v[6] not in seen:
                print(lab,*v[:5],v[6],v[-1]);seen.add(v[6])
    (out/'review.txt').write_text('\n'.join(lines)+'\n')
def main():
    p=argparse.ArgumentParser()
    p.add_argument('tags',nargs='+');p.add_argument('--threads',type=int,default=2)
    p.add_argument('--chunk',type=int,default=30000);p.add_argument('--size',type=int,default=4500)
    p.add_argument('--err',type=float,default=.19);p.add_argument('--suffix',default='')
    p.add_argument('--loose',action='store_true');p.add_argument('--ten',action='store_true')
    p.add_argument('--until',default='2026-12-19T00:18:15+00:00')
    args=p.parse_args();alg=Wire(args.size,args.err);end=dt.datetime.fromisoformat(args.until).timestamp()
    for tag in args.tags:
        if tag=='test':test_wire(alg);continue
        folder=ROOT/'results'/tag;out=folder/('wire'+args.suffix);out.mkdir(exist_ok=True)
        cfg=json.loads((folder/'settings.json').read_text());meta=out/'options.json'
        opts=dict(size=args.size,err=args.err,ten=args.ten,loose=args.loose,channel=sha(ROOT/'results/noise/channels.json'),
                  c=sha(ROOT/'src/wire.c'),py=sha(ROOT/'src/wire.py'))
        if meta.exists():assert opts==json.loads(meta.read_text())
        else:meta.write_text(json.dumps(opts))
        jobs=[f for f in sorted(folder.glob('???.npz')) if not (out/(f.stem+'.json')).exists()]
        with cf.ThreadPoolExecutor(args.threads) as pool:
            futures=[pool.submit(scan_wire,folder,out,cfg,f,alg,args,end) for f in jobs]
            for fut in futures:fut.result()
        summarize_wire(out)
if __name__=='__main__':main()
