"""Render a region of the archived JPEG through MuPDF at a readable size,
leaving the originals untouched. Fractions of page width and height.
"""
from reels import *
import argparse
p=argparse.ArgumentParser()
p.add_argument('stem');p.add_argument('pages',type=int,nargs='+')
p.add_argument('--box',type=float,nargs=4,default=[.11,.37,.91,.72])
p.add_argument('--width',type=int,default=1024)
a=p.parse_args()
for i in a.pages:
    f=src/a.stem/f'{a.stem}-{i:04d}.jpg'
    if not f.exists():print('no image',i);continue
    with pm.open(f) as doc:
        pg=doc[0];w,h=pg.rect.width,pg.rect.height
        b=pm.Rect(*(v*m for v,m in zip(a.box,[w,h,w,h])))
        k=a.width/b.width;pix=pg.get_pixmap(matrix=pm.Matrix(k,k),clip=b,colorspace=pm.csGRAY)
        pix.save(tmp/(f.stem+'-crop.png'))
