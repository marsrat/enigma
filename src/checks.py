r"""Repeat the build.ps1 control suite with an isolated copy of its inputs.
For example, after .\build.ps1 -Destination build\recheck, run
.venv\Scripts\python.exe src\checks.py --build build/recheck.
The new temporary folder is kept in tmp for inspection. No original
result or reference source can be replaced by the runs under test.
"""
from pathlib import Path
import tempfile,shutil,subprocess,sys,os,re,argparse,time,hashlib,json
root=Path(__file__).resolve().parents[1]
def main(args):
    assert __debug__
    ps=(root/'build.ps1').read_text()
    cases=re.findall(r"'([a-z0-9_]+\.py(?: test)?)'",ps.split('foreach ($t in @(')[1].split(')) {')[0])
    assert len(cases)>=20
    source=(root/args.build).resolve();assert source.is_relative_to(root/'build')
    (root/'tmp').mkdir(exist_ok=True)
    folder=Path(tempfile.mkdtemp(dir=root/'tmp',prefix='verify-')).resolve()
    assert folder.parent==root/'tmp'
    print('Isolated verification folder',folder,flush=True)
    for item in ['src','data','sources/jbiyh/data','sources/spruch','results/lx4','results/lx5','results/lx6','results/noise']:
        shutil.copytree(root/item,folder/item,ignore=shutil.ignore_patterns('__pycache__','*.pyc','*.tmp','*.part'))
    for name in ['1941freq.zip','torognes-german_quadgrams.txt','g-army-messages.html',
                 'g-army-july-1941.html','ultimate-enigma.html']:
        shutil.copy2(root/'sources'/name,folder/'sources'/name)
    (folder/'build').mkdir()
    names={f.stem for f in (root/'src').glob('*.c')}|{'menu2','twins'}
    hashes={}
    for name in sorted(names):
        filename=name+'.dll'
        shutil.copy2(source/filename,folder/'build'/filename)
        hashes[filename]=hashlib.sha256((folder/'build'/filename).read_bytes()).hexdigest()
    print('Native builds',len(names),hashes,flush=True)
    env=dict(os.environ,PYTHONIOENCODING='utf-8',OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
    env.pop('PYTHONPATH',None)
    failed=[];start=time.time()
    for case in cases:
        t=time.time();parts=case.split();print('Checking',case,flush=True)
        p=subprocess.run([sys.executable,'-u',str(folder/'src'/parts[0]),*parts[1:]],cwd=folder,
                         env=env,capture_output=True,text=True,encoding='utf-8',errors='replace')
        (folder/(parts[0]+'.log')).write_text(p.stdout+p.stderr,encoding='utf-8')
        print(p.stdout.strip()[-480:] if p.returncode==0 else (p.stdout+p.stderr)[-1400:],flush=True)
        if p.returncode:failed.append(case)
        print('PASS' if not p.returncode else 'FAIL',case,round(time.time()-t,2),flush=True)
    if 'machine.py' not in failed:
        assert (folder/'data/messages.json').read_bytes()==(root/'data/messages.json').read_bytes()
        print('Re-extraction of the archived transcriptions matched data/messages.json byte for byte.',flush=True)
    print(len(cases)-len(failed),'of',len(cases),'passed in',round(time.time()-start,2),'seconds. Failed',failed,flush=True)
    if failed:raise SystemExit(1)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--build',default='build');main(p.parse_args())

