"""Direct GPU four-gram trial with a 475,228 byte table in cache.
It uses the exact same keyspace boundaries as search.py, with a separate
driver so baseline runs cannot silently switch model."""
from qgram import *
import search,sys
from search import arguments
def code(ct):
    lines=[]
    k=0
    for i,c in enumerate(ct):
        if c=='-':k=0;continue
        x='abcd'[k%4]
        a,b,d=('abcd'[(k+j)%4] for j in (1,2,3))
        if not k and not lines:lines.append('int d;')
        lines.append(f'{x}=P(rot[{26*i}+P({ABC.index(c)})]);')
        if k==1:lines.append('s+=ng[456976+17576+26*a+b];')
        if k==2:lines.append('s+=ng[456976+676*a+26*b+c];')
        if k>=3:lines.append(f's+=ng[(({a}*26+{b})*26+{d})*26+{x}];')
        k+=1
    return '\n    '.join(lines)
def main(a):
    assert a.tl==0 and a.model.startswith('q')
    search.code=code;search.choose_ng=lambda a:table(a.model);search.checkscore=check
    search.main(a)
    import hashlib
    out=ROOT/'results'/a.tag/'qsearch.json'
    out.write_text(json.dumps({fn:hashlib.sha256((ROOT/'src'/fn).read_bytes()).hexdigest() for fn in ['qsearch.py','qgram.py','sa.cl','search.py']},indent=2))
if __name__=='__main__':main(arguments())

