"""Public CC0 EAD finding aids, German Federal Archives, no login.
Use the Windows certificate store via the system curl. This only retrieves
metadata, not access-restricted document images."""
from reels import *
import re,html,xml.etree.ElementTree as et
base='https://open-data.bundesarchiv.de/ddb-ead/'
def get(name,rel):
    p=src/('barch-'+name)
    if p.is_file():return p.read_bytes()
    url=base+rel
    assert not any(x in rel for x in ('..','://','?'))
    raw=sp.run(['curl.exe','--location','--fail','--silent','--show-error','--max-time','55',url],capture_output=True,creationflags=0x08000000,check=True).stdout
    if len(raw)<100:raise ValueError(len(raw))
    print(url,len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
    p.write_bytes(raw);return raw
def listing(k):
    rel=f'Findbuch{k}/'
    try:
        s=get(f'Findbuch{k}.html',rel).decode('utf8','replace')
    except Exception as e:print(k,repr(e));return []
    names=[x for x in re.findall(r'href="([^"]*)"',s) if not x.startswith(('?','/'))]
    print('directory',k,len(names),names[:2],names[-2:],flush=True)
    return [(up.unquote(x),rel+x) for x in names]
def getentries(name):
    root=et.fromstring((src/('barch-'+name)).read_bytes())
    for item in root.iter():item.tag=item.tag.split('}')[-1]
    for c in root.iter('c'):
        did=c.find('did')
        if did is None:continue
        def txt(t):return ' '.join(' '.join(t.itertext()).split())
        yield c.get('id'),txt(did),c
def choose(pat,save=False):
    with cf.ThreadPoolExecutor(2) as pool:
        for result in pool.map(listing,range(1,7)):
            for name,link in result:
                if not re.search(pat,name,re.I):continue
                print(name,link,flush=True)
                if save and name.endswith('.xml'):get(name,link)
if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    if sys.argv[1]=='list':choose(sys.argv[2],len(sys.argv)>3)
    if sys.argv[1]=='view':
        for id,txt,item in getentries(sys.argv[2]):
            if re.search(sys.argv[3],txt,re.I):print(id,txt[:230])

