import urllib.request as u, concurrent.futures as cf,pathlib
def get(f):
    url="https://www.cryptocellar.org/bgac/"+f
    p=pathlib.Path("sources")/f
    if not p.exists(): p.write_bytes(u.urlopen(url,timeout=25).read())
    print(p,p.stat().st_size)
if __name__=="__main__":
    with cf.ThreadPoolExecutor(3) as pool:list(pool.map(get,"1941-msg-list.html 1941-msg-list-unbroken.html g-army-messages.html e-keys-jun-oct-1941.html g-army-july-1941.html e-keys-july-1941.html".split()))
