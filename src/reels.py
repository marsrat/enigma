"""Fetch specified public NARA publications via the archive catalog, or
index a page range by OCR. Page numbers in filenames are PDF numbers (1-based).
The OCR text is for discovery only. Verify important readings on the image.
"""
from machine import ROOT
import sys,os,urllib.request as u,urllib.parse as up, json, subprocess as sp
from pathlib import Path
import concurrent.futures as cf,hashlib,shutil
import pymupdf as pm
src=ROOT/'sources/archive';src.mkdir(exist_ok=True)
tmp=ROOT/'tmp/pdfs';tmp.mkdir(exist_ok=True,parents=True)
def catalog(query,filename):
    path=src/(filename+'.json')
    url='https://catalog.archives.gov/proxy/records/search?'+up.urlencode(query)
    if not path.exists() or not path.read_bytes().startswith(b'{'):
        req=u.Request(url,headers={'Accept':'application/json'})
        b=u.urlopen(req,timeout=35).read()
        json.loads(b)
        path.write_bytes(b)
    return json.loads(path.read_bytes())['body']['hits']['hits']
def reel(micro,number,collection,download=True):
    h=catalog(dict(ancestorNaId=collection,q=number,limit=10,page=1),f'{micro}-{number}-search')
    stem=f'{micro}-{int(number):04d}'
    for hit in h:
        r=hit['_source']['record']
        for x in r.get('digitalObjects',[]):
            if x['objectFilename'].lower()!=stem.lower()+'.pdf':continue
            url=x['objectUrl'];print(hit['_id'],r['title'],url,x['objectFileSize'],flush=True)
            p=src/(stem+'.pdf')
            if not download:return
            if not p.exists():
                assert url.startswith('https://catalog.archives.gov/media')
                with u.urlopen(url,timeout=90) as f, p.with_suffix('.part').open('wb') as outf:shutil.copyfileobj(f,outf)
                assert p.with_suffix('.part').stat().st_size==x['objectFileSize']
                p.with_suffix('.part').replace(p)
            assert p.stat().st_size==x['objectFileSize']
            print(p,len(pm.open(p)),hashlib.sha256(p.read_bytes()).hexdigest())
            return
    print('No exact object.',[(x['_id'],x['_source']['record']['title']) for x in h])
def image(p,page,clip=True,scale=2):
    with pm.open(src/(p+'.pdf')) as doc:
        q=doc[page-1];w,h=q.rect.width,q.rect.height
        area=pm.Rect(w*.068,h*.148,w*.93,h*.935) if clip else q.rect
        im=q.get_pixmap(matrix=pm.Matrix(scale,scale),clip=area,colorspace=pm.csGRAY,alpha=False)
        return im.tobytes('png')
def index(p,a,b,clip=True,scale=2,psm=6,threads=3):
    d=src/(p+'-ocr');d.mkdir(exist_ok=True)
    def one(page):
        path=d/('%04d.txt'%page)
        if path.exists():return
        b=image(p,page,clip,scale)
        proc=sp.run(['tesseract','stdin','stdout','--tessdata-dir',str(ROOT/'data/tess'),'-l','deu','--psm',str(psm)],
        input=b,stdout=sp.PIPE,stderr=sp.PIPE,env=dict(os.environ,OMP_THREAD_LIMIT='1'),creationflags=0x08000000)
        if proc.returncode!=0:raise RuntimeError(proc.stderr)
        path.write_bytes(proc.stdout)
        print(p,page,len(proc.stdout),flush=True)
    with cf.ThreadPoolExecutor(threads) as pool:list(pool.map(one,range(a,b+1)))
if __name__=='__main__':
    act,p,*args=sys.argv[1:]
    if act=='fetch':reel(p,args[0],args[1],len(args)==2)
    if act=='index':index(p,*map(int,args))
    if act=='view':
        for x in args:
            (tmp/f'{p}-{x}.png').write_bytes(image(p,int(x),True,1.65))

