"""Create an offline review kit, separate from the resumable search state.
Only files in the explicitly listed research directories are considered.
Never include a virtual environment, cache, DLL, or executable.
"""
from pathlib import Path
import zipfile,hashlib,time
root=Path(__file__).resolve().parents[1]
folder="Enigma-1941-notebook"
dest=root/(folder+'.zip')
intro="""This is a portable review copy of a six-hour historical experiment.
Read RESULTS.md first. LABBOOK.md records the research and failures.
No new solution is claimed. Known plaintexts in controls are test data.

Use the original workspace to resume. This smaller copy includes the
code, controls, reference transcripts, crib lists, plans, logs and
selected result summaries. It omits large candidate arrays, most
per-order output, the large National Archives films, the local runtime,
and the compiled libraries. Some links in the full notebook therefore
refer to files outside this copy. See the source URLs in LABBOOK.md.

Do not treat a journal entry in this copy as evidence that all arrays
needed to resume are present. To prevent accidental checkpoint reuse,
the bulk journals are only in the full original workspace. The small
LXACA control directories lx4, lx5 and lx6 are included in full.
Extract to a separate directory. The SHA-256 list within this archive
covers the members of the portable copy only.
"""
def selected(p):
    parts=p.parts
    if p.suffix in ('.dll','.pyc','.pyo','.part','.tmp','.exe') or '__pycache__' in parts:return False
    if len(parts)==1:return p.suffix in ('.md','.ps1','.txt')
    if parts[0] in ('src','data'):return True
    if parts[0]=='logs':return not p.name.startswith(('kit-','manifest-'))
    if parts[0]=='sources':
        if len(parts)==2:return p.suffix in ('.html','.txt','.md','.zip','.pdf') or p.name=='torognes-LICENSE'
        return parts[1]=='spruch' or parts[1]=='jbiyh' and (parts[2]=='data' or p.name in ('README.md','LICENSE'))
    if parts[0]=='results':
        if len(parts)==2:return p.suffix in ('.csv','.json','.md','.txt')
        if parts[1] in ('lx4','lx5','lx6','noise','replay','discontinuity','k-road3','abend','k-abend','k-abend6','e-kol'):return p.suffix not in ('.jsonl',) or parts[1]!='k-road3'
        if p.name in ('plan.json','settings.json','tested.txt','inputs.json','summary.json','audit.json','review.txt','strict.txt','options.json','next','certificate.json'):return True
        return p.name=='review.json' and (root/p).stat().st_size<1500000
    return False
def run():
    stamp=time.time();tmp=dest.with_suffix('.part')
    files=list(p for p in root.iterdir() if p.is_file())
    for item in ('src','data','logs','results','sources/spruch','sources/jbiyh/data'):
        files.extend(f for f in (root/item).rglob('*') if f.is_file())
    for item in ('sources','sources/jbiyh'):
        files.extend(f for f in (root/item).iterdir() if f.is_file())
    sums={}
    with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=2) as z:
        def put(k,data):
            assert k not in sums
            z.writestr(folder+'/'+k,data)
            sums[k]=hashlib.sha256(data).hexdigest()
        put('READ-ME-FIRST.txt',intro.encode())
        for p in sorted(files):
            f=p.relative_to(root)
            if selected(f):put(f.as_posix(),p.read_bytes())
        z.writestr(folder+'/PORTABLE.sha256',''.join(h+'  '+k+'\n' for k,h in sums.items()))
    with zipfile.ZipFile(tmp,'r') as z:
        assert len(z.namelist())==len(sums)+1
        for k,h in sums.items():assert hashlib.sha256(z.read(folder+'/'+k)).hexdigest()==h
        assert len(z.read(folder+'/PORTABLE.sha256').splitlines())==len(sums)
    tmp.replace(dest)
    print('Checked',len(sums),'entries.',dest.name,dest.stat().st_size,'bytes',hashlib.sha256(dest.read_bytes()).hexdigest(),round(time.time()-stamp,2),'seconds')
if __name__=='__main__':run()
