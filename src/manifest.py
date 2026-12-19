"""SHA-256 inventory of the research record.

Default writes CHECKSUMS.sha256 afresh. Use --incremental during long runs to
reuse digests for files with identical length and last-write time. Use --check
without --incremental for independent verification. Temporary files, packages,
build caches and the checksum file itself are outside the scope of this list.
"""
from pathlib import Path
from collections import defaultdict
import argparse,os,json,hashlib,datetime
root=Path(__file__).resolve().parents[1]
inventory=root/'CHECKSUMS.sha256';cache=root/'tmp/checksum-cache.json'
def files():
    for f in root.iterdir():
        if f.is_file() and f.suffix in ('.md','.ps1','.txt','.csv','.json'):yield f
    for f in (root/'build').glob('*.dll'):yield f
    for folder in ('src','sources','data','logs','results'):
        for top,dirs,names in os.walk(root/folder):
            dirs[:]=[u for u in dirs if u not in ('.git','__pycache__','.venv','.pytest_cache')]
            for name in names:
                if name.endswith(('.tmp','.tmp.npz','.tmp.npy','.part','.pyc','.pyo')):continue
                if folder=='logs' and name.startswith('manifest-'):continue
                yield Path(top)/name
def digest(f):
    h=hashlib.sha256()
    with f.open('rb') as src:
        while (b:=src.read(2**20)):h.update(b)
    return h.hexdigest()
def status(f):
    s=f.stat()
    return [s.st_size,s.st_mtime_ns]
def run(a):
    skip=total=changed=0;counts=defaultdict(lambda:[0,0]);new={}
    pool=json.loads(cache.read_text(encoding='utf8')) if a.incremental and cache.is_file() else {}
    expected={}
    if a.check:
        for line in inventory.read_text(encoding='utf-8').splitlines():
            h,k=line.split('  ',1);assert len(h)==64 and k not in expected
            expected[k]=h
    pending={f.relative_to(root).as_posix():f for f in files()};deferred=[]
    for k in sorted(pending):
        if a.check and k not in expected:continue
        f=pending[k]
        try:
            st=status(f)
            if pool.get(k,[0,0])[:2]==st:
                h=pool[k][2];skip+=1
            else:
                h=digest(f)
                if status(f)!=st:deferred.append(k);continue
        except (PermissionError,FileNotFoundError):
            deferred.append(k);continue
        new[k]=[*st,h];bucket=counts[k.split('/')[0] if '/' in k else 'root']
        bucket[0]+=1;bucket[1]+=st[0];total+=st[0]
        if a.check and expected[k]!=h:
            changed+=1;print('CHANGED',k,flush=True)
    print(datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds'),len(new),'files',total,'bytes',skip,'reused cache entries',flush=True)
    print(dict(counts),flush=True)
    if deferred:print('In motion or unavailable',deferred[:50],flush=True)
    if a.check:
        missing=set(expected)-set(new);extra=set(pending)-set(expected)
        print(len(expected),'listed',changed,'different',len(missing),'missing or in motion',len(extra),'additional files')
        if missing:print(sorted(missing)[:20])
        if changed or missing:raise SystemExit(1)
    else:
        cache.parent.mkdir(exist_ok=True)
        tmp=cache.with_suffix('.part');tmp.write_text(json.dumps(new,ensure_ascii=False),encoding='utf-8');tmp.replace(cache)
        if a.strict and deferred:raise SystemExit('Unstable files, keep the previous checksum list and retry.')
        data=''.join(h+'  '+k+'\n' for k,(_,_,h) in new.items())
        stamp=inventory.with_suffix('.tmp');stamp.write_text(data,encoding='utf-8',newline='');stamp.replace(inventory)
    print('Manifest SHA-256',digest(inventory),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--check',action='store_true');p.add_argument('--incremental',action='store_true')
    p.add_argument('--strict',action='store_true');run(p.parse_args())

