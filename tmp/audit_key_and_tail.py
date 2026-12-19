import sys, pathlib, collections, json
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
import machine, paths
import numpy as np
from enigma.machine import EnigmaMachine

ROOT = pathlib.Path(__file__).resolve().parents[1]
ct = machine.messages()['KLJBO']['ct']
ct_d41 = ct[:40] + ct[41:]
plug = 'BZ CH EW GT IY JO LX MQ PU RV'
pt_target = 'WOBLEIBTABENDMELDUNGFRAGEROEMFUENFSEQSARMKORPS'

MORSE = {
    'A':'.-','B':'-...','C':'-.-.','D':'-..','E':'.','F':'..-.','G':'--.','H':'....',
    'I':'..','J':'.---','K':'-.-','L':'.-..','M':'--','N':'-.','O':'---','P':'.--.',
    'Q':'--.-','R':'.-.','S':'...','T':'-','U':'..-','V':'...-','W':'.--','X':'-..-',
    'Y':'-.--','Z':'--..'
}
def lev(a, b):
    dp = list(range(len(b)+1))
    for i, ca in enumerate(a, 1):
        ndp = [i]
        for j, cb in enumerate(b, 1):
            ndp.append(min(dp[j]+1, ndp[j-1]+1, dp[j-1]+(ca!=cb)))
        dp = ndp
    return dp[-1]

def make(ring='X G E', p=plug):
    return EnigmaMachine.from_key_sheet(rotors='I IV II', reflector='B', ring_settings=ring, plugboard_settings=p)

# 1. Check adjacent-Enigma-keyboard typos combined with mdist<=1!
kb_rows = ['QWERTZUIO', 'ASDFGHJK', 'PYXCVBNML']
kb_pos = {c: (r, i) for r, row in enumerate(kb_rows) for i, c in enumerate(row)}
def kb_adj(ch):
    r0, c0 = kb_pos[ch]
    return [x for x, (r, c) in kb_pos.items() if abs(r-r0)<=1 and abs(c-c0)<=1 and x != ch]

print('=== 1. Adjacent Enigma keyboard typo + Morse mdist<=1 on 38:Y(S), 45:A(P), 37:N(Q), 15,18,23 ===')
for slot, exp, obs_ct in [(15,'E','V'), (18,'U','G'), (23,'A','T'), (37,'Q','N'), (38,'S','Y')]:
    m = make('X G E'); m.set_display('FSL'); m.process_text('A'*(slot-1)); d = m.get_display()
    hits = []
    for k in [exp] + kb_adj(exp):
        mm = make('X G E'); mm.set_display(d)
        c2 = mm.process_text(k)
        md = lev(MORSE[obs_ct], MORSE[c2])
        if md <= 1:
            hits.append(f'type={k}->ct={c2}(m={md})')
    print(f'  slot {slot} (exp {exp}, ct {obs_ct}): {hits}')
# Also drop41 slot 45 (orig 46:A, exp P)
m = make('X G E'); m.set_display('FSL'); m.process_text('A'*44); d = m.get_display()
hits = []
for k in ['P'] + kb_adj('P'):
    mm = make('X G E'); mm.set_display(d)
    c2 = mm.process_text(k)
    md = lev(MORSE['A'], MORSE[c2])
    if md <= 1:
        hits.append(f'type={k}->ct={c2}(m={md})')
print(f'  d41 slot 45 (orig 46, exp P, ct A): {hits}')

# Also check if clerk typed Q/S/A/R/M/K/O/R/P/S right-hand shifted / 1 key left/right!
print('  Direct decrypt of slot 38 (Y->O) & d41 slot 45 (A->E) keyboard neighbors:')
print('    O adj:', kb_adj('O'), '  (exp S -> dist=', ((kb_pos['O'][0]-kb_pos['S'][0])**2 + (kb_pos['O'][1]-kb_pos['S'][1])**2)**0.5, ')')
print('    E adj:', kb_adj('E'), '  (exp P -> dist=', ((kb_pos['E'][0]-kb_pos['P'][0])**2 + (kb_pos['E'][1]-kb_pos['P'][1])**2)**0.5, ')')

# 2. Check l_step / m_step / r_step anomalies at slots 41..50 on q=18 (drop41) and q=17 (drop41)
print('\n=== 2. Check rotor stepping anomalies at 44..49 (drop41) ===')
b = np.array(machine.board(plug), 'u1')
A = 'ABCDEFGHIJKLMNOPQRSTUVWXYZ'
# scr shape is (676, 26, 26) -> reshape (17576, 26)
scr = paths.scrambler('142', 'B').reshape(17576, 26)
# Wait: display in paths.scrambler is core (display - ring)! Verify on q=18 slot 1!
# core0 of q=18 pre-press is IMH, post-press is IMI!
def core_idx(s):
    return (A.index(s[0])*676 + A.index(s[1])*26 + A.index(s[2]))
def idx_to_s(i):
    return A[i//676] + A[(i//26)%26] + A[i%26]
def dec_core(ci, ch):
    return A[int(b[scr[ci, b[A.index(ch)]]])]

# verify core at slot 1..43 on q=18 (XGE = 23, 6, 4)
def disp_to_core(d, r):
    return ''.join(A[(A.index(d[i])-A.index(r[i]))%26] for i in range(3))

# Check slot 1..5
assert dec_core(core_idx(disp_to_core('FSM', 'XGE')), 'Y') == 'W', dec_core(core_idx(disp_to_core('FSM', 'XGE')), 'Y')
# Check l-stepped (and m-stepped, r-skipped, r-doubled) at slot 44, 45, 46, 47 on q=18 (post-press cores)
# q=18 pre-press at 43 is FTB -> post-press is FTC -> core = disp_to_core(FTC, XGE) = ING
for label, ring, start in [('q18','XGE','FSL'), ('q17','QVF','YHM'), ('q16','PJG','XVN')]:
    m = make(' '.join(ring)); m.set_display(start)
    m.process_text('A'*43)
    c43 = disp_to_core(m.get_display(), ring) # post-press 43
    L0, M0, R0 = A.index(c43[0]), A.index(c43[1]), A.index(c43[2])
    print(f'\n  --- {label} (post-43 core={c43}, orig 45-50 = -A-UVV at slots 44..49) ---')
    # Check ALL (dl, dm, dr) with dl in (-1,0,1), dm in (-1,0,1,2), dr in (-2,-1,0,1,2) applied at slot 44, OR l-step at 46
    hits = []
    # Also check specifically l-step (+1 on L) at slots 44..49:
    for dL in (-1, 0, 1):
        for dM in (-1, 0, 1, 2):
            for dR in (-2, -1, 0, 1, 2):
                # normal steps from 44..49 (with m_step at 46 for q18)
                seq = []
                # simulate from post-43 core shifted by (dL, dM, dR)
                l, mm_, r = (L0+dL)%26, (M0+dM)%26, (R0+dR)%26
                for off, ch in enumerate('-A-UVV'):
                    # step R; if normal q18 steps M at 46, mimic it using (slot == 46)
                    r = (r + 1) % 26
                    if (label == 'q18' and 44+off == 46) or (label == 'q16' and 44+off == 44):
                        mm_ = (mm_ + 1) % 26
                    if label == 'q17' and 44+off == 45:
                        mm_ = (mm_ + 1) % 26
                    if label == 'q17' and 44+off == 46:
                        l = (l + 1) % 26; mm_ = (mm_ + 1) % 26
                    ci = l*676 + mm_*26 + r
                    seq.append('-' if ch=='-' else dec_core(ci, ch))
                out = ''.join(seq)
                if out[1] == 'P' or 'X' in out[3:] or out[3:] in ('PSX','ABT','END','KDO','DIV','SST','QUA','QUX','QIX','ANT','BER','AKX','IBX'):
                    hits.append(((dL,dM,dR), out))
    print(f'  Shifted (dL,dM,dR) hitting 45=P: {[(d,o) for d,o in hits if o[1]=="P"]}')
    print(f'  Shifted (dL,dM,dR) hitting clean 47..49: {[(d,o) for d,o in hits if o[3:] in ("PSX","ABT","END","KDO","DIV","SST","QUA","QUX","QIX","ANT","BER","AKX","IBX")]}')
    # Also check specifically: on q=18, what if L stepped by +1 at slot 46 (when M stepped E->F)?
    if label == 'q18':
        for lstep_at in (44, 45, 46, 47, 48):
            l, mm_, r = L0, M0, R0
            seq = []
            for off, ch in enumerate('-A-UVV'):
                slot = 44 + off
                r = (r + 1) % 26
                if slot == 46:
                    mm_ = (mm_ + 1) % 26
                if slot == lstep_at:
                    l = (l + 1) % 26
                ci = l*676 + mm_*26 + r
                seq.append('-' if ch=='-' else dec_core(ci, ch))
            print(f'    q18 extra L+1 at slot {lstep_at}: {"".join(seq)}')
        # What if M did NOT step at 46?
        for mstep_at in [None, 44, 45, 46, 47, 48, 49]:
            l, mm_, r = L0, M0, R0
            seq = []
            for off, ch in enumerate('-A-UVV'):
                slot = 44 + off
                r = (r + 1) % 26
                if slot == mstep_at:
                    mm_ = (mm_ + 1) % 26
                ci = l*676 + mm_*26 + r
                seq.append('-' if ch=='-' else dec_core(ci, ch))
            print(f'    q18 M+1 at {mstep_at}: {"".join(seq)}')
    if label == 'q17':
        # What if L did NOT step at 46?
        l, mm_, r = L0, M0, R0
        seq = []
        for off, ch in enumerate('-A-UVV'):
            slot = 44 + off
            r = (r + 1) % 26
            if slot == 45:
                mm_ = (mm_ + 1) % 26
            ci = l*676 + mm_*26 + r
            seq.append('-' if ch=='-' else dec_core(ci, ch))
        print(f'    q17 WITHOUT L+1/double-step at 46: {"".join(seq)}')

# 3. Check ALL 1-move, 1-replace, 2-swap plugboard edits on q=18 drop41 (46 chars, 42 legible)
print('\n=== 3. Plugboard r<=2 edits on q=18 (drop41) scored on WOBLEIBTABENDMELDUNGFRAGEROEMFUENFSEQSARMKORPS ===')
# Compute core sequence for slots 1..49 of q=18
m = make('X G E'); m.set_display('FSL')
cores = []
for i in range(49):
    m.process_text('A')
    cores.append(core_idx(disp_to_core(m.get_display(), 'XGE')))
cores = np.array(cores, 'i4')
pt_arr = np.array([A.index(c) for c in pt_target], 'i4')
ct_arr = np.array([-1 if c=='-' else A.index(c) for c in ct_d41[:46]], 'i4')
obs_idx = np.flatnonzero(ct_arr >= 0)
obs_ct = ct_arr[obs_idx]
obs_pt = pt_arr[obs_idx]
obs_co = cores[obs_idx]
# Baseline
base_b = np.array(machine.board(plug), 'u1')
def score_board(bv):
    dec = bv[scr[obs_co, bv[obs_ct]]]
    return int(np.sum(dec == obs_pt))

base_sc = score_board(base_b)
print(f'  Baseline matches on 1..46 (42 legible, drop41): {base_sc}/42')
pairs = [tuple(sorted((A.index(p[0]), A.index(p[1])))) for p in plug.split()]
used = {x for pr in pairs for x in pr}
free = [x for x in range(26) if x not in used]

def mk_b(plist):
    bv = np.arange(26, dtype='u1')
    for x, y in plist:
        bv[x] = y; bv[y] = x
    return bv

best = []
# 0-pair drop (9 pairs)
for i in range(10):
    pl = pairs[:i] + pairs[i+1:]
    sc = score_board(mk_b(pl))
    if sc >= base_sc:
        best.append((sc, 'drop', [A[x]+A[y] for x,y in [pairs[i]]]))
# 11-pair add
for x, y in ((free[i], free[j]) for i in range(len(free)) for j in range(i+1, len(free))):
    sc = score_board(mk_b(pairs + [(x,y)]))
    if sc >= base_sc:
        best.append((sc, 'add', [A[x]+A[y]]))
# 1-move
for i in range(10):
    a, c = pairs[i]
    rest = pairs[:i] + pairs[i+1:]
    for keep in (a, c):
        for f in free:
            sc = score_board(mk_b(rest + [(keep, f)]))
            if sc >= base_sc:
                best.append((sc, 'move', [f'{A[a]}{A[c]}->{A[keep]}{A[f]}']))
# 1-replace
for i in range(10):
    a, c = pairs[i]
    rest = pairs[:i] + pairs[i+1:]
    for x, y in ((free[j], free[k]) for j in range(len(free)) for k in range(j+1, len(free))):
        sc = score_board(mk_b(rest + [(x,y)]))
        if sc >= base_sc:
            best.append((sc, 'repl', [f'{A[a]}{A[c]}->{A[x]}{A[y]}']))
# 2-swap
for i in range(10):
    for j in range(i+1, 10):
        a, c = pairs[i]; x, y = pairs[j]
        rest = [pairs[k] for k in range(10) if k not in (i,j)]
        for np1, np2 in [((a,x),(c,y)), ((a,y),(c,x))]:
            sc = score_board(mk_b(rest + [np1, np2]))
            if sc >= base_sc:
                best.append((sc, 'swap', [f'{A[a]}{A[c]},{A[x]}{A[y]}->{A[np1[0]]}{A[np1[1]]},{A[np2[0]]}{A[np2[1]]}']))
best.sort(reverse=True)
print(f'  Edits with score >= {base_sc}: {len(best)}')
for item in best[:25]:
    print('   ', item)

# 4. Also check ALL 17576 IMI? No, check ALL 361? No, check if ANY 1-edit fixes 38:Y->S OR 45:A->P specifically!
print('\n=== 4. Check which exact errors occur in q=18 drop41 (1..46) for best edits above ===')
for sc, kind, desc in best[:10]:
    if sc > base_sc:
        print(f'  FOUND BETTER: {sc} {kind} {desc}')
# Also check exact board with ALL 2-move? No, check just touching Y(24), O(14), I(8), J(9), S(18), A(0), E(4), W(22), P(15), U(20), V(21), R(17), N(13), Q(16)
print('  Note: positions of each key letter in KLJBO CT (1..46, drop41):')
for ch in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
    ps = [i+1 for i, c in enumerate(ct_d41[:46]) if c == ch]
    if ps:
        print(f'    CT {ch}: {ps}')
print('  And specifically check 38:Y, 45:A:')
print('    pos 38 (Y): 38:O (want S). Other Y in 1..46: pos 32 -> E (want E).')
print('    d41 pos 45 (A): 45:E (want P). Other A in 1..46: NONE!')
print('    d41 pos 47 (U): 47:N. Other U in 1..46: NONE!')
print('    d41 pos 48,49 (V,V): 48:Q, 49:A. Other V in 1..46: pos 13->B, pos 15->H (want E, m=1).')
