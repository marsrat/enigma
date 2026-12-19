"""Build deterministic local follow-ups from archived review files.
Do not use this to re-create a list after later adding to its parents.
The actual lists used are frozen in data and results/TAG/inputs.json.
"""
from pathlib import Path
import argparse,json
R=Path(__file__).resolve().parents[1]
def select(a):
    seen=set();lines=[];selected=set();comment=[]
    for f in (R/'data').glob('radius-*.txt'):
        for text in f.read_text().splitlines():
            if text and not text.startswith('#'):
                t,w,r,s,d,h,p=text.split(maxsplit=6)
                if int(d)>=a.radius:seen.add((t,w,r,s,p))
    for tag in a.tags:
        path=R/'results'/tag
        label=json.loads((path/'settings.json').read_text())['target']
        for kind,quota in [('passage',a.passage),('contextual',a.context)]:
            if not quota:continue
            summary=json.loads((path/kind/'summary.json').read_text())
            comment.append(f'# {tag} {kind} at {summary["orders"]} orders. Max {quota} per class.')
            for key,arr in summary['top'].items():
                if kind=='passage' and not key.startswith('ten-'):continue
                count=0
                for v in arr:
                    w=v.get('w',v.get('order'));g=v['ring'];s=v['start'];p=v['plug']
                    sk=(label,w,g,s,p)
                    if sk in seen or sk[:4] in selected:continue
                    term=v.get('guess','.')
                    if kind=='passage' and v['segments']:
                        _,i,t=max(v['segments']);term='.'*(i-1)+t
                        word=v['raw']
                        extra={'MELDUNGFRA':'MELDUNGFRAGE','ERSTELLUNGDE':'ERSTELLUNGDER',
                               'LEINSIEGFRIE':'LEINSIEGFRIED','EINSIEGFRIE':'EINSIEGFRIED',
                               'EBSTOFFIN':'EBSTOFFIN','PFLEGUN':'PFLEGUNG','GEZXSCHNEID':'GEZXSCHNEIDER'}
                        term=('.'*(i-1)+extra.get(t,t))[:len(word)]
                    if len(p.split())!=10:continue
                    lines.append(' '.join([label,w,g,s,str(a.radius),term,p]))
                    seen.add(sk);selected.add(sk[:4]);count+=1
                    if count>=quota:break
    assert lines
    dest=R/'data'/a.file
    with dest.open('x') as f:f.write('\n'.join(comment+lines)+'\n')
    print(dest,len(lines),'new hypotheses')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file');p.add_argument('tags',nargs='+')
    p.add_argument('--passage',type=int,default=0);p.add_argument('--context',type=int,default=0)
    p.add_argument('--radius',type=int,choices=[3,4],default=4)
    select(p.parse_args())
