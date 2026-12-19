"""Read-only checkpoint inspector. Never invokes a command.
Report pending ranges on disk and print a PowerShell command with an
explicit replacement UTC deadline. Choose a new tag for changed settings.
Run inside the saved workspace, with no active process on that tag.
"""
import argparse,datetime,json,re,shlex
import ledger
from machine import ROOT
by_tag_first={'shortform.py'}
by_target={'search.py','stripe.py','qsearch.py','guided.py','lanes.py','jsearch.py','jgap.py',
           'jointlanes.py','rolling.py','drift.py','anchor.py','covers.py','scatter.py','drop.py',
           'multicrib.py','physical.py','gapfix.py','groupcover.py','cribs.py','twins.py'}
def launches():
    out={}
    for line in (ROOT/'logs/jobs.txt').read_text(encoding='utf-8-sig').splitlines():
        parts=line.split(maxsplit=3)
        if len(parts)!=4:continue
        time,pid,job,cmd=parts
        if not cmd.startswith('src/'):continue
        args=shlex.split(cmd,posix=False)
        if len(args)<2 or '--bench' in args or args[1] in ('test','review'):continue
        exe=args[0][4:]
        if exe in by_tag_first:tag=args[1]
        elif exe in by_target and len(args)>2:tag=args[2]
        else:continue
        if not re.fullmatch('[a-zA-Z0-9_-]+',tag):continue
        if '--plan' in args and tag in out:continue
        if '--plan' in args:args.remove('--plan')
        if '--until' in args:
            j=args.index('--until')
            del args[j:j+2]
        out[tag]=(time,job,args)
    return out
def state(d):
    if (d/'plan.json').exists():return ledger.template(d)
    if (d/'settings.json').exists():return ledger.batch(d)
    return None
def quote(x):
    return "'"+x.replace("'","''")+"'"
def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('tag',nargs='*')
    p.add_argument('--until',help='UTC deadline with timezone, e.g. YYYY-MM-DDTHH:MM:SS+00:00')
    a=p.parse_args()
    if a.until:
        end=datetime.datetime.fromisoformat(a.until)
        if end.tzinfo is None or end.utcoffset()!=datetime.timedelta(0):p.error('use UTC with an explicit +00:00 offset')
        if end<=datetime.datetime.now(datetime.timezone.utc):p.error('deadline must be in the future')
    history=launches()
    if a.tag:tags=a.tag
    else:
        data=ledger.js(ledger.R/'inventory.json')
        print('Selected from the inventory written',data['snapshot'])
        tags=[r['tag'] for r in data['campaigns']+data['menus'] if r['done']<r['planned']]
    for tag in tags:
        if not re.fullmatch('[a-zA-Z0-9_-]+',tag):p.error('invalid tag')
        d=ledger.R/tag;r=state(d)
        if not r:
            print(tag,'No supported saved campaign. Inspect the logs.')
            continue
        print(tag,r['target'],f"{r['done']}/{r['planned']}",'uncompleted',r['remaining'] or 'none')
        if r['done']==r['planned']:
            print('All input work units have a checkpoint. Check the review stage separately.')
            continue
        if (d/'STOP').is_file():
            print('Paused with a STOP marker. Preserve or rename the marker before resuming.')
        if tag not in history:
            print('No launch line matched. Consult LABBOOK.md and the saved plan.')
            continue
        stamp,job,args=history[tag]
        print('Original launch',stamp,'log',job)
        exe=ROOT/args[0]
        assert exe.is_file() and exe.resolve().parent==(ROOT/'src').resolve()
        cfg=ledger.js(d/('plan.json' if (d/'plan.json').exists() else 'settings.json'))
        changed=[k for k,v in cfg.get('src',{}).items() if not (ROOT/'src'/k).is_file() or ledger.fp(ROOT/'src'/k)!=v]
        if changed:print('Source differs. Review before reusing a tag.',changed)
        if not a.until:
            print('Pass --until with a new UTC cutoff to print a PowerShell command.')
            continue
        if '--until' not in exe.read_text(encoding='utf8') and args[0][4:] not in {'guided.py','jointlanes.py','jsearch.py','lanes.py','jgap.py','qsearch.py','stripe.py'}:
            print('No supported deadline option for this command. Inspect the original launch.')
            continue
        print('& '+quote(r'.\.venv\Scripts\python.exe')+' -u '+' '.join(quote(v) for v in args+['--until',a.until]))
    if not tags:print('No pending campaigns in this inventory.')
if __name__=='__main__':main()

