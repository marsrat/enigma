import sys, pathlib, itertools, collections
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
import machine
from enigma.machine import EnigmaMachine

ROOT = pathlib.Path(__file__).resolve().parents[1]
ct = machine.messages()['KLJBO']['ct']
plug = 'BZ CH EW GT IY JO LX MQ PU RV'
pt_target = 'WOBLEIBTABENDMELDUNGFRAGEROEMFUENFSEQSARMKORPS'

MORSE = {
    'A':'.-','B':'-...','C':'-.-.','D':'-..','E':'.','F':'..-.','G':'--.','H':'....',
    'I':'..','J':'.---','K':'-.-','L':'.-..','M':'--','N':'-.','O':'---','P':'.--.',
    'Q':'--.-','R':'.-.','S':'...','T':'-','U':'..-','V':'...-','W':'.--','X':'-..-',
    'Y':'-.--','Z':'--..'
}
REV_MORSE = {v: k for k, v in MORSE.items()}

def lev(a, b):
    dp = list(range(len(b)+1))
    for i, ca in enumerate(a, 1):
        ndp = [i]
        for j, cb in enumerate(b, 1):
            ndp.append(min(dp[j]+1, ndp[j-1]+1, dp[j-1]+(ca!=cb)))
        dp = ndp
    return dp[-1]

def make(ring='X G E', p=plug, ref='B', rotors='I IV II'):
    return EnigmaMachine.from_key_sheet(rotors=rotors, reflector=ref, ring_settings=ring, plugboard_settings=p)

def dec_with_holes(s, ring='X G E', start='FSL', p=plug):
    m = make(ring, p)
    m.set_display(start)
    out = []
    for c in s:
        if c == '-':
            m.process_text('A')
            out.append('-')
        else:
            out.append(m.process_text(c))
    return ''.join(out)

# Load lexicon
words = set()
for fn in ('data/fieldwords.txt', 'data/vocab_all.txt'):
    fp = ROOT / fn
    if fp.exists():
        for line in fp.read_text(encoding='utf-8', errors='ignore').splitlines():
            w = line.strip().split()[0].upper() if line.strip() else ''
            if w.isalpha():
                words.add(w)
# Also add military tokens from controls
import json
ctrl = json.load(open(ROOT / 'data/controls.json'))

print('=== 1. Check all 16 keep/drop subsets of written dots {34, 41, 45, 47} (q=18) ===')
dots = [33, 40, 44, 46]  # 0-based
for mask in range(16):
    dropped = [dots[i] for i in range(4) if (mask >> i) & 1]
    s = ''.join(ch for idx, ch in enumerate(ct) if idx not in dropped)
    d = dec_with_holes(s, 'X G E', 'FSL')
    sc_tail = sum(1 for i in range(34, min(len(d), len(pt_target))) if d[i] != '-' and d[i] == pt_target[i])
    print(f'  drop={[x+1 for x in dropped]!s:18s} len={len(s)}  30..end={d[29:]}  match_35..46={sc_tail}')

print('\n=== 2. Check ALL SE??AR / FUEN?SE??AR words in lexicon (50k+) ===')
se_ar = sorted(w for w in words if len(w) == 6 and w.startswith('SE') and w.endswith('AR'))
print(f'  6-letter SE??AR ({len(se_ar)}): {se_ar}')
# Also check prefix matching SE?OAR, SELO??, ?ELOAR, SE??A?
sel_6 = sorted(w for w in words if len(w) == 6 and w[:2] == 'SE' and w[3] == 'O' and w[4:] == 'AR')
print(f'  SE_OAR: {sel_6}')
elo_6 = sorted(w for w in words if len(w) == 6 and w[1:] == 'ELOAR')
print(f'  _ELOAR: {elo_6}')
sel_5 = sorted(w for w in words if len(w) == 5 and w.startswith('SEL') and w[3] in 'AO')
print(f'  5-letter SEL[AO]?: {sel_5[:40]}')
selo_p = sorted(w for w in words if w.startswith('SELO') or w.startswith('ELOAR'))
print(f'  SELO*/ELOAR*: {selo_p}')
# Check all 4-letter SE?? and AR* completions starting at 39:
se_4 = sorted(w for w in words if len(w) == 4 and w.startswith('SE'))
print(f'  SE__ words matching SELO at >=2/4 or 3/4: {[w for w in se_4 if sum(a==b for a,b in zip(w, "SELO"))>=3]}')
# Check if AR + MKO could be a word/place/abbrev OTHER than ARMKORPS:
armk = sorted(w for w in words if 'ARMKO' in w or 'MKO' in w)
print(f'  lexicon containing MKO: {armk[:40]}')

print('\n=== 3. Check 38:Y Morse tricks (complement, reverse, transposition 37-38, split/merge 36-40) ===')
m = make('X G E'); m.set_display('FSL'); m.process_text('A'*37)
d38 = m.get_display()
for label, ch in [('Y raw', 'Y'), ('Y rev (--.- = Q)', 'Q'), ('Y comp (.-.. = L)', 'L'), ('Y drop1 (.-- = W)', 'W'), ('Y drop4 (-.- = K)', 'K')]:
    mm = make('X G E'); mm.set_display(d38)
    print(f'  pos 38 {label:20s}: CT={ch} -> PT={mm.process_text(ch)}')
# Swap 37,38 (NY -> YN) and other adjacent swaps in 34..50
print('  Adjacent swaps in 35..50 (q=18, literal):')
for i in range(34, 49):
    if ct[i] == ct[i+1]: continue
    s = list(ct); s[i], s[i+1] = s[i+1], s[i]
    d = dec_with_holes(''.join(s), 'X G E', 'FSL')
    print(f'    swap({i+1},{i+2}) {ct[i]}{ct[i+1]}->{ct[i+1]}{ct[i]}: 35..end={d[34:]}')

print('  Adjacent swaps in 35..49 (q=18, drop41):')
ct_d41 = ct[:40] + ct[41:]
for i in range(34, 48):
    if ct_d41[i] == ct_d41[i+1]: continue
    s = list(ct_d41); s[i], s[i+1] = s[i+1], s[i]
    d = dec_with_holes(''.join(s), 'X G E', 'FSL')
    print(f'    d41 swap({i+1},{i+2}) {ct_d41[i]}{ct_d41[i+1]}->{ct_d41[i+1]}{ct_d41[i]}: 35..end={d[34:]}')

print('\n=== 4. Check Morse split/merge of 37-38 (N Y = -. -.--) and 46-50 (A - U V V) ===')
# Can removing 1 dot/dash from Y give a split into 2 letters, or merging 37+38?
comb37_38 = MORSE['N'] + MORSE['Y']
print(f'  37+38 raw morse: {MORSE["N"]} | {MORSE["Y"]}  (concat: {comb37_38})')
splits = []
for k in range(1, len(comb37_38)):
    a, b = comb37_38[:k], comb37_38[k:]
    if a in REV_MORSE and b in REV_MORSE:
        mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*36)
        p1 = mm.process_text(REV_MORSE[a]); p2 = mm.process_text(REV_MORSE[b])
        splits.append(f'{REV_MORSE[a]}({a})+{REV_MORSE[b]}({b}) -> {p1}{p2}')
print('  Re-split 37+38 ->', splits)

# Re-split 36+37+38 (T N Y)
comb36_38 = MORSE['T'] + MORSE['N'] + MORSE['Y']
print(f'  36+37+38 raw morse: {MORSE["T"]} | {MORSE["N"]} | {MORSE["Y"]} (len {len(comb36_38)})')
hits_36 = []
for i in range(1, len(comb36_38)-1):
    for j in range(i+1, len(comb36_38)):
        a, b, c = comb36_38[:i], comb36_38[i:j], comb36_38[j:]
        if a in REV_MORSE and b in REV_MORSE and c in REV_MORSE:
            mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*35)
            pt3 = mm.process_text(REV_MORSE[a]+REV_MORSE[b]+REV_MORSE[c])
            if pt3 in ('EQS', 'EHS', 'ECS') or pt3[0] == 'E' and pt3[2] == 'S':
                hits_36.append(f'{REV_MORSE[a]}{REV_MORSE[b]}{REV_MORSE[c]}->{pt3}')
print('  Re-split 36-38 matching E?S ->', hits_36)

# Re-split 37+38+39 (N Y B)
comb37_39 = MORSE['N'] + MORSE['Y'] + MORSE['B']
hits_37 = []
for i in range(1, len(comb37_39)-1):
    for j in range(i+1, len(comb37_39)):
        a, b, c = comb37_39[:i], comb37_39[i:j], comb37_39[j:]
        if a in REV_MORSE and b in REV_MORSE and c in REV_MORSE:
            mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*36)
            pt3 = mm.process_text(REV_MORSE[a]+REV_MORSE[b]+REV_MORSE[c])
            if pt3[1] == 'S' or pt3[2] == 'A':
                hits_37.append(f'{REV_MORSE[a]}{REV_MORSE[b]}{REV_MORSE[c]}->{pt3}')
print('  Re-split 37-39 matching ?S? or ??A ->', [h for h in hits_37 if 'QS' in h or 'SA' in h])

# Re-split 38+39 (Y B)
comb38_39 = MORSE['Y'] + MORSE['B']
hits_38 = []
for k in range(1, len(comb38_39)):
    a, b = comb38_39[:k], comb38_39[k:]
    if a in REV_MORSE and b in REV_MORSE:
        mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*37)
        pt2 = mm.process_text(REV_MORSE[a]+REV_MORSE[b])
        hits_38.append(f'{REV_MORSE[a]}({a})+{REV_MORSE[b]}({b})->{pt2}')
print('  Re-split 38+39 ->', hits_38)

# Re-split 48+49+50 (U V V = ..- ...- ...-)
comb48_50 = MORSE['U'] + MORSE['V'] + MORSE['V']
print(f'\n  48+49+50 raw morse: {MORSE["U"]} | {MORSE["V"]} | {MORSE["V"]} (concat: {comb48_50})')
# Check 4-letter re-split of UVV into 45..48 or 46..49 or 47..50!
for start_slot in (45, 46, 47):
    hits3 = []
    for i in range(1, len(comb48_50)-1):
        for j in range(i+1, len(comb48_50)):
            a, b, c = comb48_50[:i], comb48_50[i:j], comb48_50[j:]
            if a in REV_MORSE and b in REV_MORSE and c in REV_MORSE:
                mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*(start_slot-1))
                pt3 = mm.process_text(REV_MORSE[a]+REV_MORSE[b]+REV_MORSE[c])
                if pt3 in ('RPS', 'PSX', 'XAB', 'XAK', 'XIB', 'XQU', 'QUX', 'ABT', 'END', 'DIV', 'KDO', 'SST') or pt3.startswith('RP') or pt3.startswith('PS'):
                    hits3.append(f'{REV_MORSE[a]}{REV_MORSE[b]}{REV_MORSE[c]}->{pt3}')
    print(f'  Re-split 48-50 (3 letters) at slot {start_slot}: {hits3}')
# Also 2-letter / 4-letter re-split of 48-50 for RPS at 44..46, 45..47, 46..48
for start_slot in (44, 45, 46, 47):
    hits4 = []
    for i in range(1, len(comb48_50)-2):
        for j in range(i+1, len(comb48_50)-1):
            for k in range(j+1, len(comb48_50)):
                a,b,c,d = comb48_50[:i], comb48_50[i:j], comb48_50[j:k], comb48_50[k:]
                if all(x in REV_MORSE for x in (a,b,c,d)):
                    mm = make('X G E'); mm.set_display('FSL'); mm.process_text('A'*(start_slot-1))
                    pt4 = mm.process_text(REV_MORSE[a]+REV_MORSE[b]+REV_MORSE[c]+REV_MORSE[d])
                    if 'RPS' in pt4 or pt4 in words or pt4.startswith('RP') or pt4.startswith('PSX'):
                        hits4.append(f'{REV_MORSE[a]}{REV_MORSE[b]}{REV_MORSE[c]}{REV_MORSE[d]}->{pt4}')
    if hits4:
        print(f'  Re-split 48-50 (4 letters) at slot {start_slot}: {hits4[:20]}')

print('\n=== 5. Check ALL 1-insert and 1-delete + 2-edit shifts in 35..50 for q=16,17,18 ===')
# Specifically: suppose 41 is dropped (so 42..44 = MKO at 41..43), what if 45 or 46 or 47 or 48 is shifted by ±1 or ±2 (insert/delete a second time)?
for label, ring, start in [('q16','P J G','XVN'), ('q17','Q V F','YHM'), ('q18','X G E','FSL')]:
    print(f'  --- {label} (after drop41, NWK->MKO at 41..43) ---')
    # Check what 45..50 (orig: - A - U V V) decodes to if shifted so that each letter gets offset d in [-2..+2]
    m = make(ring); m.set_display(start); m.process_text('A'*40)
    # table[slot][ch] for slot 41..55
    tbl = {}
    for s in range(41, 56):
        dp = m.get_display()
        tbl[s] = {}
        for ch in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
            mm = make(ring); mm.set_display(dp)
            tbl[s][ch] = mm.process_text(ch)
        m.set_display(dp); m.process_text('A')
    # Try deleting 1 more letter (or inserting 1 dot) at any position after 44
    tail = ct[44:] # orig 45..50 = '-A-UVV'
    # Insert k dots (0,1,2,3) at position p (before orig 45, 46, 47, 48, 49, 50)
    for k in (0, 1, 2):
        for p in range(len(tail)):
            s2 = tail[:p] + ('-'*k) + tail[p:]
            dec = ''.join('-' if c=='-' else tbl[44+i][c] for i, c in enumerate(s2) if 44+i <= 55)
            # check matches against RPS (44,45,46)
            score = sum(1 for a, b in zip(dec[:3], 'RPS') if a == b)
            if score >= 1 or 'X' in dec:
                print(f'    ins {k} dot(s) before orig {45+p}: {dec} (RPS={score}/3)')
    # Wait: what if orig 45..50 is a DIFFERENT offset because 45 (dot) was actually 0, 2, or 3 letters, and 47 (dot) was 0, 2, or 3 letters?
    # Print ALL (slot_of_A, slot_of_UVV) where A=P or UVV contains X/RPS/ending
    print('    Checking independent slot of 46:A (44..52):', [(s, tbl[s]['A']) for s in range(44, 53)])
    print('    Checking independent slot of 48-50:UVV (44..52):', [(s, tbl[s]['U']+tbl[s+1]['V']+tbl[s+2]['V']) for s in range(44, 53)])

print('\n=== 6. Check if 46:A, 48:U, 49:V, 50:V matches ANY of the 29 historical spellings / repeats / abbreviations ===')
# Wait: check Morse mdist of 38:Y vs ALL 26 letters and print exact edit diff
print('  pos 38 Y (-.--), Morse distance to every CT letter:')
by_d = collections.defaultdict(list)
m = make('X G E'); m.set_display('FSL'); m.process_text('A'*37); d38 = m.get_display()
for ch in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
    mm = make('X G E'); mm.set_display(d38)
    ptch = mm.process_text(ch)
    by_d[lev(MORSE['Y'], MORSE[ch])].append(f'{ch}({MORSE[ch]})->{ptch}')
for d in sorted(by_d):
    print(f'    d={d}: {by_d[d]}')
