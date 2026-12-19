"""Make a read-only inventory of saved campaigns, including interruptions.
Counts refer to jobs actually completed. Plans, controls, and repairs are
kept distinct. The GPU may try many stochastic paths per rotor setup.
No tested count is a number of eliminated complete machine keys.
"""
from paths import *
from collections import Counter,defaultdict
from datetime import datetime,timezone
import csv,hashlib,io
R=ROOT/'results'
TARGETS=('EHSTQ','RXPSB','KLJBO','LXACA','BYQMZ','FKQLZ','XFEDT')
def head(f,n=240):
    if f.is_file():
        with f.open(encoding='utf-8-sig',errors='replace') as fil:return fil.readline().strip()[:n]
    return ''
def fp(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def js(f):return json.loads(f.read_text(encoding='utf-8-sig'))
def read_journal(f):
    if f.is_file():
        with f.open(encoding='utf8') as file:
            for ln in file:
                if ln.strip():
                    try:yield json.loads(ln)
                    except json.JSONDecodeError:
                        if ln.endswith('\n'):raise
                        break
def intervals(todo):
    s=[]
    for v in sorted(todo):
        if not s or s[-1][1]+1!=v:s.append([v,v])
        else:s[-1][1]=v
    return ','.join(str(i) if i==j else f'{i}-{j}' for i,j in s)
def template(d):
    f=d/'plan.json';cfg=js(f);n=len(cfg['tasks'])
    if 'loss' in cfg:method='post-keying segment loss'
    elif 'hypotheses' in cfg:method='indicator + shared masks'
    elif 'nrings' in cfg:method='indicator + exact menu'
    elif 'hyp' in cfg:method='substitution cover'
    elif 'targets' in cfg:method='shared masks'
    elif any('pairs' in t for t in cfg['tasks']):method='repetition'
    elif cfg.get('tries')=='rolling-v1':method='sliding substitution cover'
    elif cfg.get('tries')=='partition-v1':method='partition substitution cover'
    elif any('hyp' in t for t in cfg['tasks']):method='sampled submenus'
    else:method='local menu'
    known=set();parts=0;expanded=0;hits=0
    for x in read_journal(d/'journal.jsonl'):
        j=x['job'];assert j not in known and 0<=j<n,(d,j,n)
        known.add(j);parts+=x.get('raw',x.get('count',0));expanded+=x.get('expanded',0)
        if isinstance(x.get('hits'),list):hits+=len(x['hits'])
    pending=set(range(n))-known
    summary=head(d/'review.txt') or head(d/'strict.txt')
    if (d/'review.json').is_file():
        try:summary=str(js(d/'review.json').get('summary',''))[:500]
        except json.JSONDecodeError:summary='review in progress'
    return dict(tag=d.name,target=cfg['target'],method=method,ref=cfg.get('ref','B'),
        done=len(known),planned=n,remaining=intervals(pending),plan_sha256=fp(f),
        state=('complete' if not pending else 'partial' if known else 'plan only'),
        review=summary)
def batch(d):
    f=d/'settings.json';cfg=js(f)
    files=sorted(d.glob('[1-5][1-5][1-5].npz'))
    if not files or 'target' not in cfg or cfg.get('bench'):return
    t=cfg['target'];ct=cfg['ct'];n=len(ct)
    orders=cfg.get('orders','ALL');orders=ORDERS if orders=='ALL' else orders.split(',') if isinstance(orders,str) else orders
    if cfg.get('adjacent'):orders=[w for w in orders if all(a!=b for a,b in zip(w,cfg['adjacent']))]
    completed={f.stem for f in files}
    assert completed<=set(orders),(d,completed-set(orders))
    pending=set(orders)-completed
    actual=Counter()
    physical=cfg.get('paths','').startswith('physical')
    repair=bool(cfg.get('repair_args'))
    if physical:
        grid=cfg['grid'];kind=cfg['paths']
        if repair:kind='four-gram two-gap repair' if cfg.get('gap_quad') else 'physical repair'
        elif cfg.get('archive_winners'):kind='physical with two extra gaps'
        elif cfg.get('archive'):kind='physical with every restart saved'
        assert grid==len(cfg['choices'])*cfg['nrings']
    elif 'hi' in cfg:
        grid=(cfg['hi']-cfg['lo'])*17576
        kind='two extra gaps'
    else:
        seq=schedules(n)[0];cut=int(sum(seq[:,-1]<16));nr=len(seq)
        a=cfg.get('paths','no')
        cnt=dict(no=cut,slow=nr-cut,all=nr).get(a)
        if cnt is None:
            l,r=map(int,a.split(':'));cnt=r-l
        kind='normalized '+a
        if 'selection' in cfg:kind+=' plus every header fit'
        grid=cnt*17576
    for f in files:
        with np.load(f,allow_pickle=False) as z:
            cnt=len(z['ids']);actual['kept']+=cnt
            if 'lane_count' in z:
                assert int(z['visited'])==grid and int(z['lane_count'])==grid*cfg['reps']
                actual['lane_trials']+=int(z['lane_count'])
                actual['unique_terminal']+=int(z['unique_terminal'])
                actual['terminal_fits']+=int(np.count_nonzero(z['fits']))
            if 'trial_count' in z:
                assert int(z['trial_count'])==grid*cfg['reps']
                actual['lane_trials']+=int(z['trial_count'])
                actual['unique_terminal']+=int(z['unique_terminal'])
                actual['terminal_fits']+=int(z['exact_terminal'])
            if 'header_hist' in z:
                h=z['header_hist'];assert np.sum(h)==grid,(d,f)
                actual['final_indicator']+=int(h[3])
            if repair:
                actual['tried']+=int(z['tried'][0])
                for k in ('solvable','parents'):actual[k]+=int(z[k].item())
    settings=grid*len(files) if not repair else actual['parents']
    return dict(tag=d.name,target=t,kind=kind,ref=cfg.get('ref','B'),n=n,
         done=len(files),planned=len(orders),remaining=','.join(sorted(pending)),
         count=settings,restarts=cfg.get('reps',0) if not repair else 0,
         moves=cfg.get('steps',0) if not repair else 0,stored=actual['kept'],
         internal_visits=actual['tried'] if repair else 0,lane_trials=actual['lane_trials'],
         unique_terminal=actual['unique_terminal'],terminal_fits=actual['terminal_fits'],
         review=head(d/'review.txt'),settings_sha256=fp(d/'settings.json'))
def write_csv(rows,path):
    if not rows:return
    buf=io.StringIO(newline='')
    writer=csv.DictWriter(buf,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    path.write_text(buf.getvalue(),encoding='utf8',newline='')
def main():
    menus=[];runs=[];artifacts=[]
    for d in sorted(R.iterdir()):
        if not d.is_dir():continue
        if (d/'plan.json').is_file():menus.append(template(d))
        elif (d/'tested.txt').is_file() and (d/'next').is_file():
            n=len((d/'tested.txt').read_text().splitlines());k=int(head(d/'next'))
            menus.append(dict(tag=d.name,target='LXACA',method='exact phrase masks',ref='B',
                done=k,planned=n,remaining=intervals(range(k,n)),plan_sha256=fp(d/'tested.txt'),
                state='complete' if k==n else 'partial',review='See corresponding execution log'))
        elif (d/'settings.json').is_file():
            z=batch(d)
            if z:runs.append(z)
        for f in sorted(d.glob('*/review.txt')):
            artifacts.append(dict(tag=d.name,stage=f.parent.name,file=f.relative_to(ROOT).as_posix(),summary=head(f,500)))
        for file in ['contextual/summary.json','quickgap/summary.json','allgap/summary.json','passage/summary.json',
                     'replay/summary.json','summary.json','audit.json','alignment.json','extension.json','certificate.json','strict.txt']:
            f=d/file
            if not f.is_file():continue
            if f.suffix=='.json':
                try:obj=js(f)
                except json.JSONDecodeError:continue
                if isinstance(obj,dict):
                    fields={k:v for k,v in obj.items() if type(v) in [int,float,bool,str] and len(str(v))<=110}
                    if isinstance(obj.get('orders'),list):fields['orders']=len(obj['orders'])
                    info=json.dumps(fields)[:480]
                else:info=f'{len(obj)} records'
            else:info=head(f,500)
            artifacts.append(dict(tag=d.name,stage=file.split('.')[0].split('/')[0],file=f.relative_to(ROOT).as_posix(),summary=info))
        archived=sorted((d/'terminal').glob('[1-5][1-5][1-5].npy'))
        if archived:
            opt=js(d/'settings.json');restarts=1 if opt.get('archive_winners') else opt['reps']
            for saved in archived:
                ar=np.load(saved,mmap_mode='r')
                assert ar.shape==(opt['grid'],restarts) and ar.dtype==np.dtype('<u8')
            info=f"{len(archived)} orders, {len(archived)*restarts*opt['grid']:,} packed terminal boards"
            artifacts.append(dict(tag=d.name,stage='compact',file=archived[0].parent.relative_to(ROOT).as_posix(),summary=info))
    counts=Counter();assigned=Counter()
    for r in menus:
        if r['target'] in TARGETS:
            counts[r['target']]+=r['done']
            if r['done']:assigned[r['target']]+=r['planned']
    when=datetime.now(timezone.utc).isoformat(timespec='seconds')
    record=dict(snapshot=when,menu_jobs={k:counts[k] for k in TARGETS},campaigns=runs,menus=menus,reviews=artifacts)
    (R/'inventory.json').write_text(json.dumps(record,indent=1)+'\n')
    write_csv(menus,R/'menu-jobs.csv');write_csv(runs,R/'search-jobs.csv');write_csv(artifacts,R/'reviews.csv')
    lines=['# Saved campaign inventory','',f'Generated at {when} from the files on disk.','',
        'These tables describe stored work. None of the rows establishes a solution. Known-key controls appear separately. The individual experiment logs, source evidence, failed pilots and caveats are in [LABBOOK.md](../LABBOOK.md).','',
        '## Rotor searches','',
        'The setup count is the number of rotor paths or physical settings visited. Physical repairs count their input candidates. A search with random restarts can miss the right board even if it visits the right position. Different rows overlap. Kept counts the main shortlists. The review CSV gives additional compact archives of the boards reached at the end of a search.','',
        '| ID | Body | Family | Orders | Setups or parents | Restarts × moves | Kept |',
        '|---|---|---|---:|---:|---:|---:|']
    for r in sorted(runs,key=lambda r:(r['target'] not in TARGETS,r['target'],r['tag'])):
        if r['target'] not in TARGETS:continue
        steps=f"{r['restarts']} × {r['moves']:,}" if r['moves'] else 'local edits'
        lines.append(f"| [{r['tag']}]({r['tag']}/settings.json) | {r['target']} | {r['kind']} | {r['done']}/{r['planned']} | {r['count']:,} | {steps} | {r['stored']:,} |")
    lines+=['','## Crib jobs','',
        'A job may be an exact phrase, a fragment at one placement, a repetition constraint, or a subset of positions. One guess can need many jobs. Sampled jobs never constitute an exhaustive test of the underlying hypothesis. Totals exclude the plan-only rows, any single interactive tests outside the journals, and controls.','',
        ' | '.join(TARGETS),' | '.join(['---:']*len(TARGETS)),' | '.join(f'{counts[k]:,}' for k in TARGETS),'',
        '| ID | Body | Family | Jobs saved | State |','|---|---|---|---:|---|']
    for r in sorted(menus,key=lambda r:(r['target'] not in TARGETS,r['target'],r['tag'])):
        if r['target'] not in TARGETS:continue
        file='tested.txt' if r['method']=='exact phrase masks' else 'plan.json'
        lines.append(f"| [{r['tag']}]({r['tag']}/{file}) | {r['target']} | {r['method']} | {r['done']:,}/{r['planned']:,} | {r['state']} |")
    lines+=['','## Controls and continuation','',
        'Retained controls include '+', '.join(c['tag']+' ('+c['target']+')' for c in runs+menus if c['target'] not in TARGETS)+'. These do not count towards a break.','',
        'The [rotor CSV](search-jobs.csv) and [crib CSV](menu-jobs.csv) give missing orders or zero-based job ranges, hashes of settings or plans and available review summaries. The [review CSV](reviews.csv) records secondary screens. A completed sweep still needs independent verification of any proposed solution. The [launch record](../logs/jobs.txt) gives start times, tags and command arguments. See the project README for checkpoint details.','']
    (R/'INDEX.md').write_text('\n'.join(lines),encoding='utf8')
    print(when,len(runs),'batches',len(menus),'crib campaigns',len(artifacts),'review stages',dict(counts))
    print('outstanding',[(r['tag'],r['done'],r['planned']) for r in runs+menus if r['done']!=r['planned']])
if __name__=='__main__':main()
