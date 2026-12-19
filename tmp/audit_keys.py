import pathlib, re, json, html as htmlmod
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[1]

def parse_keys_html(path):
    raw = (ROOT / path).read_text(encoding='utf-8', errors='replace')
    # remove scripts/styles
    raw = re.sub(r'<(script|style)[^>]*>.*?</\1>', '', raw, flags=re.S | re.I)
    txt = htmlmod.unescape(re.sub(r'<[^>]+>', '', raw))
    return txt

print('=== FULL e-keys-july-1941.html ===')
jt = parse_keys_html('sources/e-keys-july-1941.html')
for line in jt.splitlines():
    s = line.rstrip()
    if s.strip() and ('Frode' not in s and 'gtag' not in s):
        print(s)

print('\n=== FULL e-keys-jun-oct-1941.html (June 20 - July 10) ===')
qt = parse_keys_html('sources/e-keys-jun-oct-1941.html')
show = False
for line in qt.splitlines():
    s = line.rstrip()
    if re.search(r'(2\d|30)\s+June\s+1941|0?[1-9]\s+July\s+1941|10\s+July\s+1941', s):
        show = True
    elif re.search(r'(1[1-9]|2\d|3[01])\s+July\s+1941|August|September|October', s):
        show = False
    if show and s.strip():
        print(s)
