import argparse,sys
from search import *
def control(a,wo,ring,start,plug):
    ct=a.ct or messages()[a.target]['ct'];n=len(ct);ng=loadng(a.wu,a.wb)
    e=Engine(ct,a,ng)
    id=index(wo,ring,start,n);p=plain(wo,id,plug,ct)
    print('Control',a.target,wo,ring,start,plug,id,checkscore(p,ng),p,flush=True)
    first=id-a.batch//2
    for K,T in [(1200,55),(2000,66),(3000,85),(4000,100),(6000,70),(8000,110),(12500,112)]:
        a.steps,a.temp=K,T
        t=time.time();z=[]
        for x in range(5):
            res=e.run(wo,first,a.batch,a.seed+x*1234567)
            validate(e,wo,first,res)
            sc=scores(res)
            i=id-first
            cand=plain(wo,id,plugs(res[i,4:30]),ct)
            z.append((sum(y==b for y,b in zip(p,cand)),int(sc[i]),int((sc>sc[i]).sum()),cand,plugs(res[i,4:30])))
        print(K,T,round(1e-9*a.batch*5*K*n*a.reps/(time.time()-t),2),[k[0] for k in z],max(z),flush=True)
if __name__=='__main__':
    a=arguments()
    control(a,'541','EXT','TZU','AU BI CY ET FL HK MP NR OX QV')

