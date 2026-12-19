"""Retrieve only individually selected, publicly cataloged T354 frames.
File numbers in the log and cache are NARA JPEG suffixes, not film counters.
"""
from reels import *
import re,time
def readpages(number,pages,micro='T354'):
    ids={'T354':7788697,'T313':7788523}
    hits=catalog(dict(ancestorNaId=ids[micro],q=number,limit=10,page=1),f'{micro}-{number}-search')
    d=src/f'{micro}-{number}';d.mkdir(exist_ok=True)
    files={}
    for hit in hits:
        for x in hit['_source']['record'].get('digitalObjects',[]):
            m=re.fullmatch(f'{micro}-{number}-(\\d+).jpg',x['objectFilename'],re.I)
            if m:files[int(m[1])]=(x,hit['_id'])
    def one(i):
        o,na=files[i];p=d/o['objectFilename'];url=o['objectUrl']
        assert url.startswith('https://catalog.archives.gov/media')
        if not p.exists():
            for j in range(2):
                try:
                    b=u.urlopen(url,timeout=30).read()
                    assert len(b)==o['objectFileSize'] and b.startswith(b'\xff\xd8')
                    p.write_bytes(b);print(na,i,hashlib.sha256(b).hexdigest(),flush=True);break
                except Exception as ex:
                    if j:print(na,i,'unavailable',repr(ex),flush=True);return
        with pm.open(p) as doc:
            pg=doc[0];k=1060/max(pg.rect.width,pg.rect.height)
            pg.get_pixmap(matrix=pm.Matrix(k,k),colorspace=pm.csGRAY).save(tmp/(p.stem+'.png'))
    with cf.ThreadPoolExecutor(3) as pool:list(pool.map(one,sorted(set(pages))))
if __name__=='__main__':
    pages=[]
    for x in sys.argv[2:]:
        if ':' not in x:pages.append(int(x));continue
        pages.extend(range(*map(int,x.split(':'))))
    header=sys.argv[1].split('-')
    readpages(int(header[-1]),pages,header[0] if len(header)>1 else 'T354')
