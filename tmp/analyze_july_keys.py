import pathlib, re, json, html as htmlmod
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parents[1]
raw = (ROOT / 'sources/e-keys-july-1941.html').read_text(encoding='utf-8', errors='replace')
raw = re.sub(r'<(script|style)[^>]*>.*?</\1>', '', raw, flags=re.S | re.I)
txt = htmlmod.unescape(re.sub(r'<[^>]+>', '', raw))

blocks = re.split(r'Enigma keys for (\d{2}\.\d{2}\.\d{4})', txt)[1:]
days = []
for i in range(0, len(blocks), 2):
    dt, body = blocks[i], blocks[i + 1]
    ukw = re.search(r'UKW\s*:\s*([A-Z])', body)
    wo = re.search(r'W/O\s*:\s*(\d{3})', body)
    st = re.search(r'Stecker\s*:\s*([A-Z ]+)', body)
    rg = re.search(r'Rings\s*:\s*\(?([A-Z]{3})\)?', body)
    if wo and st and rg:
        days.append((dt, ukw.group(1) if ukw else '?', wo.group(1), st.group(1).strip(), rg.group(1)))

# Add 27 June and check 16 July note (from LABBOOK)
days.insert(0, ('27.06.1941', 'B', '352', 'AV BG CH EN FU KO MS PX RY TW', 'RGP'))

cand_wo = '142'
cand_pl = 'BZ CH EW GT IY JO LX MQ PU RV'
cand_pairs = set(cand_pl.split())
cand_rings = ['PJG', 'QVF', 'XGE']
ABC = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'

print(f'=== ALL {len(days)} parsed daily keys (27 June + July 1941) ===')
print('NOTE: July 1 ring is (AAV) in parentheses with footnote: indicator does not give a credible Ringstellung.')
for dt, ukw, wo, st, rg in days:
    ps = set(st.split())
    ov = sorted(ps & cand_pairs)
    w_pos = [i + 1 for i in range(3) if wo[i] == cand_wo[i]]
    # check consecutive alphabet pairs in stecker
    consec = [p for p in ps if abs(ABC.index(p[0]) - ABC.index(p[1])) == 1]
    free = ''.join(sorted(set(ABC) - set(''.join(ps))))
    r_ov = '  '.join(f'{c}:pos{[i+1 for i in range(3) if rg[i]==c[i]]}/sh{"".join(sorted(set(rg)&set(c)))}' for c in cand_rings)
    print(f'{dt} {ukw} {wo} (w_eq={w_pos}) ring={rg}  free={free}  consec={consec}  st_ov={ov}')
    if dt in ('01.07.1941', '05.07.1941', '06.07.1941', '07.07.1941', '08.07.1941', '27.06.1941'):
        print(f'    ring overlaps: {r_ov}')

# Check statistical patterns across July 1941 (excluding uncertain 01.07 AAV):
july_cert = [d for d in days if d[0].endswith('07.1941') and d[0] != '01.07.1941']
print(f'\n=== Statistical summary over {len(july_cert)} certain July 1941 keys ===')
print('UKW counts:', Counter(d[1] for d in july_cert))
print('W/O counts:', Counter(d[2] for d in july_cert))
print('Slot 1 wheels:', Counter(d[2][0] for d in july_cert))
print('Slot 2 wheels:', Counter(d[2][1] for d in july_cert))
print('Slot 3 wheels:', Counter(d[2][2] for d in july_cert))
print('Candidate 142: slot1=1, slot2=4, slot3=2')

# Check consecutive-day wheel-order rules in July 1941 (e.g., 05->06, 06->07, 07->08, ...)
print('\nConsecutive-day pairs:')
for a, b in zip(days, days[1:]):
    d1, d2 = int(a[0][:2]), int(b[0][:2])
    m1, m2 = int(a[0][3:5]), int(b[0][3:5])
    if m1 == m2 and d2 - d1 == 1:
        same_pos = [i + 1 for i in range(3) if a[2][i] == b[2][i]]
        shared_pairs = sorted(set(a[3].split()) & set(b[3].split()))
        shared_rpos = [i + 1 for i in range(3) if a[4][i] == b[4][i]]
        shared_rlet = sorted(set(a[4]) & set(b[4]))
        print(f'  {a[0]} ({a[2]} {a[4]}) -> {b[0]} ({b[2]} {b[4]}): same_wpos={same_pos}, shared_pairs={shared_pairs}, same_rpos={shared_rpos}, shared_rlet={shared_rlet}')

# Check ring letter uniqueness within a key, repeated ring letters across month, and position frequencies
print('\nRing letter duplicates within a single day:', [(d[0], d[4]) for d in days if len(set(d[4])) < 3])
for pos in range(3):
    c = Counter(d[4][pos] for d in july_cert)
    print(f'Ring pos {pos+1} letters in {len(july_cert)} certain July days:', sorted(c.items()))
all_rlet = Counter(ch for d in july_cert for ch in d[4])
print('All ring letters in certain July days:', sorted(all_rlet.items()))
print('Candidate ring letters in certain July days:')
for cr in cand_rings:
    pos_hits = [sum(d[4][i] == cr[i] for d in july_cert) for i in range(3)]
    let_hits = [(ch, all_rlet[ch]) for ch in cr]
    print(f'  {cr}: pos_matches={pos_hits}, letter_freq={let_hits}')
    # Check ring letters vs wheel notches! (I=Q, II=E, III=V, IV=J, V=Z)
    notches = {'1':'Q','2':'E','3':'V','4':'J','5':'Z'}
    print(f'       vs 142 notches (Q,J,E): {[(cr[i], notches[cand_wo[i]], (ABC.index(cr[i])-ABC.index(notches[cand_wo[i]]))%26) for i in range(3)]}')

# Check consecutive-letter stecker pairs & alphabetical gap distribution
consec_counts = Counter(sum(abs(ABC.index(p[0]) - ABC.index(p[1])) == 1 for p in d[3].split()) for d in july_cert)
print('\nConsecutive-letter stecker pairs per day (certain July):', dict(sorted(consec_counts.items())))
cand_consec = [p for p in cand_pairs if abs(ABC.index(p[0]) - ABC.index(p[1])) == 1]
print('Candidate consecutive stecker pairs:', cand_consec)
# Check pair reuse across ALL certain July days (expected overlap of two random 10-pair boards = 10*10/325 = 0.308)
ovs = [len(set(d[3].split()) & cand_pairs) for d in july_cert]
print(f'Candidate stecker pair overlap across {len(july_cert)} certain July days: sum={sum(ovs)}, mean={sum(ovs)/len(july_cert):.2f} (expected 0.31), max={max(ovs)}')
pair_freq = Counter(p for d in july_cert for p in d[3].split())
print('Candidate pairs seen in July 1941:', {p: pair_freq[p] for p in sorted(cand_pairs) if pair_freq[p]})
# Also check exact free letters (self-steckered) distribution
cand_free = set(ABC) - set(''.join(cand_pairs))
free_ovs = [len((set(ABC) - set(''.join(d[3].split()))) & cand_free) for d in july_cert]
print(f'Candidate free letters {sorted(cand_free)} overlap across certain July days: mean={sum(free_ovs)/len(july_cert):.2f} (expected {6*6/26:.2f})')

# Also check ring-setting distance from 01.07 (AAV), 05.07 (WHJ), 06.07 (IRD), 07.07 (BUL), and H.Dv.g.14 / key-sheet rules!
# Specifically check data/historical_keys.json for any extra June/July keys not in e-keys-july-1941.html
hk = json.loads((ROOT / 'data/historical_keys.json').read_text())
print('\nhistorical_keys.json keys:', list(hk.keys())[:35])
# Check any key with wheel order 142, or near July 3 (June 28 - July 5)
for k, v in sorted(hk.items()):
    if any(t in str(k) for t in ['06', '07']) or '142' in str(v):
        print('  HK:', k, v)

# Check ALL 69 controls for wheel order & ring patterns (e.g. ring letters sharing with notch, duplicate ring letters, etc.)
ctrls = json.loads((ROOT / 'data/controls.json').read_text())
# Unique daily keys from controls
uniq_days = {}
for k, v in ctrls.items():
    uniq_days.setdefault((v.get('date','?'), v['w'], v['ring'], v['plug']), []).append(k)
print(f'\nUnique (date, w, ring, plug) in controls.json: {len(uniq_days)}')
print('Duplicate ring letters in controls:', [d for d in uniq_days if len(set(d[2])) < 3])
# Check ring position vs notch for all unique daily keys
for i in range(3):
    eq_notch = sum(d[2][i] == {'1':'Q','2':'E','3':'V','4':'J','5':'Z'}[d[1][i]] for d in uniq_days)
    print(f'  controls ring[{i+1}] == notch[{i+1}]: {eq_notch}/{len(uniq_days)}')
# Check indicator letter patterns vs ring letters
print('  PJG vs 142 notches (Q,J,E): note J == notch[2] (J)! (middle ring is literally J, wheel IV notch is J)')
print('  QVF vs 142 notches (Q,J,E): note Q == notch[1] (Q)! (left ring is literally Q, wheel I notch is Q)')
print('  XGE vs 142 notches (Q,J,E): note E == notch[3] (E)! (right ring is literally E, wheel II notch is E)')
