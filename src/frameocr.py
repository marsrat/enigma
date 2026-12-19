"""Index the JPEG pages selected with frames.py. Verify against the original."""
from reels import *
import re
def read(number,threads=2):
    label=str(number) if '-' in str(number) else f'T354-{number}'
    d=src/label;o=src/f'{label}-ocr';o.mkdir(exist_ok=True)
    def one(f):
        i=int(f.stem.split('-')[-1]);out=o/('%04d.txt'%i)
        if out.exists():return
        with pm.open(f) as doc:
            pg=doc[0];w,h=pg.rect.width,pg.rect.height
            k=2240/h
            pix=pg.get_pixmap(matrix=pm.Matrix(k,k),colorspace=pm.csGRAY,clip=pm.Rect(.044*w,.145*h,.96*w,.925*h))
            b=pix.tobytes('png')
        proc=sp.run(['tesseract','stdin','stdout','--tessdata-dir',str(ROOT/'data/tess'),'-l','deu','--psm','6'],
        input=b,stdout=sp.PIPE,stderr=sp.PIPE,env=dict(os.environ,OMP_THREAD_LIMIT='1'),creationflags=0x08000000)
        if proc.returncode!=0:raise RuntimeError(proc.stderr)
        out.write_bytes(proc.stdout)
        print(number,i,len(proc.stdout),flush=True)
    with cf.ThreadPoolExecutor(threads) as pool:list(pool.map(one,sorted(d.glob('*.jpg'))))
if __name__=='__main__':read(sys.argv[1],int(sys.argv[2]) if len(sys.argv)>2 else 2)
