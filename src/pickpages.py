"""Small inspection crops from the archival microfilm PDF reels.
Uses original pages unchanged. Clip coordinates are fractions of page."""
from reels import *
import argparse
def render(key,pages,box,width):
    doc=pm.open(src/(key+'.pdf'))
    for j in pages:
        p=doc[j-1];w=p.rect.width;h=p.rect.height
        left,top,right,bottom=box;r=pm.Rect(left*w,top*h,right*w,bottom*h)
        a=width/r.width
        p.get_pixmap(matrix=pm.Matrix(a,a),clip=r,colorspace=pm.csGRAY).save(tmp/f'{key}-{j}-look.png')
if __name__=='__main__':
    q=argparse.ArgumentParser()
    q.add_argument('key');q.add_argument('pages',nargs='+',type=int)
    q.add_argument('--box',nargs=4,type=float,default=[.1,.2,.91,.82])
    q.add_argument('--width',type=float,default=650)
    a=q.parse_args()
    render(a.key,a.pages,a.box,a.width)

