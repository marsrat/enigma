import sys, pathlib, json, re, html as htmlmod, itertools, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
import numpy as np
import machine, paths, rank, peer
from enigma.machine import EnigmaMachine

ROOT = pathlib.Path(__file__).resolve().parents[1]
W = '142'
REF = 'B'
PL = 'BZ CH EW GT IY JO LX MQ PU RV'
B0 = np.array(machine.board(PL), 'u1')
RINGS = ['XGE', 'QVF', 'PJG']

# Parse targets from g-army-july-1941.html directly so we get exact CT and indicator
raw = (ROOT / 'sources/g-army-july-1941.html').read_text(encoding='utf-8', errors='replace')
txt = htmlmod.unescape(re.sub(r'<[^>]+>', '', raw))
blocks = re.split(r'(Enigma message of \d{2}\.\d{2}\.\d{4}[^\n]*)', txt)

def get_msg(tag, nr=None):
    for i in range(1, len(blocks), 2):
        hdr = blocks[i].strip()
        if f'({tag})' in hdr and (nr is None or f'Nr. {nr},' in hdr):
            body = blocks[i + 1]
            # Extract indicator
            m_ind = re.search(r'(\d{4})\s*-\s*(\d+)\s*-\s*([A-Z]{3}\s+[A-Z]{3})', body)
            ind = m_ind.group(3) if m_ind else ''
            # Extract body starting at tag
            m_ct = re.search(r'^' + tag + r'[ \t]+([A-Z \t\-]+(?:\n[A-Z \t\-]+(?=\n|\Z))*)', body, re.M)
            ct = ''.join(m_ct.group(1).split()) if m_ct else ''
            # Note: also check Nr. 107 ABGUX which has a 3-group indicator without filed time
            if not ind:
                m_i2 = re.search(r'([A-Z]{3}\s+[A-Z]{3})\s+[A-Z]{3}', body)
                if m_i2: ind = m_i2.group(1)
            return dict(tag=tag, hdr=hdr, ind=ind, ct=ct, len=len(ct))
    return None

targets = [
    get_msg('LXACA', '100'),  # 05.07 (probably 04.07!), AK->Ib, ful, 2340, rcv 0445
    get_msg('XTMSY', '99'),   # 05.07, AK->Ib, ful, 0100, rcv 0445 (control: broken on 05.07)
    get_msg('LYASO', '73'),   # 01.07, 2gp, 0500, rcv 0532 (control: broken on 01.07, ring uncertain)
    get_msg('DEROP', '101'),  # 05.07, N.F.->Ib, 1330, rcv 1350 (control: broken on 05.07)
    get_msg('ABGUX', '107'),  # 06.07, A.K.->Ib, rcv 2032 (control: broken on 06.07)
    get_msg('ABAHP', '108'),  # 06.07, 7yv, 2050, rcv 2059 (control: broken on 06.07)
    get_msg('WEUWY', '138'),  # 09.07, footnote says doesn't break on 09.07
    get_msg('WEUWY', '140'),  # 09.07, footnote says doesn't break on 09.07
]
targets[4]['ind'] = 'FVT MML'
targets[6]['tag'] = 'WEUWY_138'
targets[7]['tag'] = 'WEUWY_140'
# Verify against messages.json where present
mj = json.loads((ROOT / 'data/messages.json').read_text())
for t in targets:
    assert t is not None and t['ct'], t
    if t['tag'] in mj:
        assert t['ct'] == mj[t['tag']]['ct'], (t['tag'], t['ct'], mj[t['tag']]['ct'])
    print(f"Loaded {t['tag']:5s} len={t['len']:3d} ind={t['ind']!r:9s} | {t['hdr']}")

# Load German quadgram scorer (torognes) for an independent second blind German score!
qg_path = ROOT / 'sources/torognes-german_quadgrams.txt'
qg_log = None
if qg_path.exists():
    qg = np.full(26**4, 1.0, 'f8')
    for line in qg_path.read_text(encoding='utf-8').splitlines():
        if not line.strip(): continue
        s, n = line.split()
        if len(s) != 4 or not all('A' <= c <= 'Z' for c in s): continue
        idx = (((ord(s[0])-65)*26 + (ord(s[1])-65))*26 + (ord(s[2])-65))*26 + (ord(s[3])-65)
        qg[idx] = int(n) + 1
    qg /= qg.sum()
    qg_log = np.log10(qg).astype('f4')
    print('Loaded torognes German quadgrams.')

def score_qg(arr):
    # arr: (N, L) uint8 (0..25, 26='-')
    N, L = arr.shape
    if L < 4 or qg_log is None:
        return np.zeros(N, 'f4')
    a = arr.astype('i4')
    out = np.zeros(N, 'f4')
    cnt = np.zeros(N, 'f4')
    for i in range(L - 3):
        x0, x1, x2, x3 = a[:, i], a[:, i+1], a[:, i+2], a[:, i+3]
        ok = (x0 < 26) & (x1 < 26) & (x2 < 26) & (x3 < 26)
        idx = np.where(ok, ((x0 * 26 + x1) * 26 + x2) * 26 + x3, 0)
        out += np.where(ok, qg_log[idx], 0.0)
        cnt += ok
    return out / np.maximum(cnt, 1.0)

def blind_score(arr):
    # rank.features returns [ws, mx, lg, lm, rep]
    feats = rank.features(arr)
    ws, mx, lg, lm, rep = feats.T
    lang = ws + mx * 0.47 + np.maximum(0, rep - 12) * 0.65 + lm * 0.35
    qgs = score_qg(arr)
    return lang, qgs, feats

# Verify positive control (JBIYH on its real key) to show scale of scores
ctrl_j = json.loads((ROOT / 'data/controls.json').read_text())['JBIYH']
j_arr = np.array([[machine.ABC.index(c) for c in ctrl_j['pt'][:20]]], 'u1')
j_arr_full = np.array([[machine.ABC.index(c) for c in ctrl_j['pt']]], 'u1')
jl20, jq20, _ = blind_score(j_arr)
jlf, jqf, _ = blind_score(j_arr_full)
print(f'Positive control JBIYH (len=20): lang={jl20[0]:.2f}, qg={jq20[0]:.2f} | (len=55): lang={jlf[0]:.2f}, qg={jqf[0]:.2f}')
ctrl_x = json.loads((ROOT / 'data/controls.json').read_text())['XIVFG']
xl, xq, _ = blind_score(np.array([[machine.ABC.index(c) for c in ctrl_x['pt']]], 'u1'))
print(f'Positive control XIVFG (len=26): lang={xl[0]:.2f}, qg={xq[0]:.2f}  ({ctrl_x["pt"]})')
ctrl_n = json.loads((ROOT / 'data/controls.json').read_text())['NZGRZ']
nl, nq, _ = blind_score(np.array([[machine.ABC.index(c) for c in ctrl_n['pt']]], 'u1'))
print(f'Positive control NZGRZ (len=35): lang={nl[0]:.2f}, qg={nq[0]:.2f}')

# Enumerate all 17,576 starts for a given (tag, ct, ring, board_arr)
displays = np.arange(17576, dtype='i4')
dims = np.array([676, 26, 1], 'i4')

def sweep_17576(tag, ct, ind, ring, b_arr):
    rg_id = rank.namecode(ring)
    rings = np.full(17576, rg_id, 'i4')
    bs = np.tile(b_arr, (17576, 1))
    ids = peer.project(W, len(ct), rings, displays)
    pts = rank.decipher(W, ct, ids, bs, REF)
    lang, qgs, feats = blind_score(pts)
    # Indicator check
    ind_str = ''
    ind_st = None
    ind_rank_l = ind_rank_q = None
    ind_pt = ''
    if ind:
        g, e = ind.split()
        ind_st = machine.crypt(W, ring, g, machine.plugs(b_arr), e, REF)
        ind_j = rank.namecode(ind_st)
        ind_pt = rank.strpt(pts[ind_j])
        ind_rank_l = int(np.sum(lang > lang[ind_j])) + 1
        ind_rank_q = int(np.sum(qgs > qgs[ind_j])) + 1
        ind_str = f'ind({ind})->{ind_st}: lang={lang[ind_j]:.2f}(#{ind_rank_l}) qg={qgs[ind_j]:.2f}(#{ind_rank_q}) {ind_pt[:60]}'
    top_l = np.argsort(-lang)[:3]
    top_q = np.argsort(-qgs)[:3]
    return dict(ind_str=ind_str, ind_st=ind_st, ind_pt=ind_pt,
                top_l=[(rank.display(int(j)), float(lang[j]), float(qgs[j]), rank.strpt(pts[j])) for j in top_l],
                top_q=[(rank.display(int(j)), float(lang[j]), float(qgs[j]), rank.strpt(pts[j])) for j in top_q],
                max_l=float(lang[top_l[0]]), max_q=float(qgs[top_q[0]]))

print('\n=== PART A: Exact candidate plugboard (142 / B / BZ CH EW GT IY JO LX MQ PU RV) ===')
for t in targets:
    print(f'\n--- {t["tag"]} (len={t["len"]}, ind={t["ind"]}) ---')
    for ring in RINGS:
        res = sweep_17576(t['tag'], t['ct'], t['ind'], ring, B0)
        print(f'  ring={ring} | {res["ind_str"]}')
        st0, l0, q0, p0 = res['top_l'][0]
        print(f'    top_lang: {st0} lang={l0:6.2f} qg={q0:5.2f}  {p0[:80]}')
        st1, l1, q1, p1 = res['top_q'][0]
        if st1 != st0:
            print(f'    top_qg  : {st1} lang={l1:6.2f} qg={q1:5.2f}  {p1[:80]}')

# Null calibration for LXACA (len=20) on 3 shuffled ciphertexts
print('\n=== Null calibration: shuffled LXACA (len=20, 17,576 starts, ring=XGE) ===')
rng = np.random.default_rng(19410704)
lx_ct = next(t['ct'] for t in targets if t['tag'] == 'LXACA')
for si in range(3):
    arr = list(lx_ct); rng.shuffle(arr); sct = ''.join(arr)
    res = sweep_17576('SHUF', sct, '', 'XGE', B0)
    st0, l0, q0, p0 = res['top_l'][0]
    st1, l1, q1, p1 = res['top_q'][0]
    print(f'  shuf{si+1}: max_lang={l0:6.2f} ({st0} {p0}) | max_qg={q1:5.2f} ({st1} {p1})')

# PART B: Radius <= 2 plugboard tweaks (using radius.dll OR exact enumeration for radius=1/2!)
# First test ALL radius=1 tweaks (share >=9 pairs or 2-swap sharing 8 pairs = 360 boards) x 17,576 starts on LXACA!
# Actually check exact radius <= 2 (share >= 8 of 10 original pairs) on LXACA at written indicator AND all 1-move/1-repl/2-swap across ALL 17,576 starts!
def gen_r1_boards(b_init):
    ps = [(i, int(b_init[i])) for i in range(26) if i < b_init[i]]
    fr = [i for i in range(26) if b_init[i] == i]
    out = {}
    out[bytes(b_init)] = 'base'
    for u, v in ps:
        for keep in (u, v):
            for f in fr:
                nb = b_init.copy(); nb[u]=u; nb[v]=v; nb[keep]=f; nb[f]=keep
                out[bytes(nb)] = f'move({machine.ABC[u]}{machine.ABC[v]}->{machine.ABC[keep]}{machine.ABC[f]})'
        for f1, f2 in itertools.combinations(fr, 2):
            nb = b_init.copy(); nb[u]=u; nb[v]=v; nb[f1]=f2; nb[f2]=f1
            out[bytes(nb)] = f'repl({machine.ABC[u]}{machine.ABC[v]}->{machine.ABC[f1]}{machine.ABC[f2]})'
    for (a, b1), (c, d) in itertools.combinations(ps, 2):
        for x1, y1, x2, y2 in ((a, c, b1, d), (a, d, b1, c)):
            nb = b_init.copy(); nb[x1]=y1; nb[y1]=x1; nb[x2]=y2; nb[y2]=x2
            out[bytes(nb)] = f'swap({machine.ABC[a]}{machine.ABC[b1]},{machine.ABC[c]}{machine.ABC[d]})'
    return [(np.frombuffer(k, 'u1'), v) for k, v in out.items()]

def gen_share8_boards(b_init):
    # ALL 10-pair boards sharing >= 8 of the 10 pairs in b_init
    ps = [(i, int(b_init[i])) for i in range(26) if i < b_init[i]]
    fr = [i for i in range(26) if b_init[i] == i]
    seen = set()
    # Keep 8 pairs, choose 2 pairs from remaining 10 letters (4 old + 6 free = 10 letters -> C(10,2)*C(8,2)/2 = 630? No, 10*9/2 * 8*7/2 / 2 = 630!)
    def two_pairs(rem):
        for i in range(1, len(rem)):
            a, b = rem[0], rem[i]
            rest = rem[1:i] + rem[i+1:]
            for j in range(len(rest)):
                for k in range(j + 1, len(rest)):
                    yield ((a, b), (rest[j], rest[k]))
    for idx_drop in itertools.combinations(range(10), 2):
        kept = [ps[i] for i in range(10) if i not in idx_drop]
        rem = sorted(fr + [x for i in idx_drop for x in ps[i]])
        # Pick 2 disjoint pairs from rem (10 choose 4 = 210, x3 pairings = 630)
        for quad in itertools.combinations(rem, 4):
            q0, q1, q2, q3 = quad
            for p1, p2 in (((q0,q1),(q2,q3)), ((q0,q2),(q1,q3)), ((q0,q3),(q1,q2))):
                nb = np.arange(26, dtype='u1')
                for u, v in kept + [p1, p2]:
                    nb[u] = v; nb[v] = u
                seen.add(bytes(nb))
    return [np.frombuffer(k, 'u1') for k in seen]

r1 = gen_r1_boards(B0)
s8 = gen_share8_boards(B0)
print(f'\n=== PART B: Plugboard tweaks: r1={len(r1)} boards, share>=8 (radius<=2)={len(s8)} boards ===')

# B1: ALL share>=8 boards on written indicators for ALL targets x 3 rings!
bs_s8 = np.stack(s8)
print(f'-- B1: ALL {len(s8)} share>=8 boards at written indicator (x3 rings) --')
for t in targets:
    if not t['ind']: continue
    g, e = t['ind'].split()
    best_l = []; best_q = []
    for ring in RINGS:
        rg_id = rank.namecode(ring)
        st_arr = peer.decodeind(W, np.full(len(s8), rg_id, 'i4'), bs_s8, t['ind'], REF)
        ids = peer.project(W, len(t['ct']), np.full(len(s8), rg_id, 'i4'), st_arr)
        pts = rank.decipher(W, t['ct'], ids, bs_s8, REF)
        lang, qgs, _ = blind_score(pts)
        jl = int(np.argmax(lang)); jq = int(np.argmax(qgs))
        best_l.append((float(lang[jl]), ring, rank.display(int(st_arr[jl])), float(qgs[jl]), rank.strpt(pts[jl]), machine.plugs(bs_s8[jl])))
        best_q.append((float(qgs[jq]), ring, rank.display(int(st_arr[jq])), float(lang[jq]), rank.strpt(pts[jq]), machine.plugs(bs_s8[jq])))
    best_l.sort(reverse=True); best_q.sort(reverse=True)
    bl = best_l[0]; bq = best_q[0]
    print(f'  {t["tag"]:5s} best_lang: {bl[1]}/{bl[2]} lang={bl[0]:6.2f} qg={bl[3]:5.2f} {bl[4][:60]} | {bl[5]}')
    if bq[4] != bl[4]:
        print(f'  {t["tag"]:5s} best_qg  : {bq[1]}/{bq[2]} lang={bq[3]:6.2f} qg={bq[0]:5.2f} {bq[4][:60]} | {bq[5]}')

# B2: LXACA full 17,576 starts x ALL 361 r1 boards x 3 rings!
print(f'\n-- B2: LXACA (len=20) x {len(r1)} r1 boards x 17,576 starts (6.3M per ring) --')
t0 = time.time()
top_lx_l = []
top_lx_q = []
for ring in RINGS:
    rg_id = rank.namecode(ring)
    ids = peer.project(W, len(lx_ct), np.full(17576, rg_id, 'i4'), displays)
    for b_arr, desc in r1:
        bs = np.tile(b_arr, (17576, 1))
        pts = rank.decipher(W, lx_ct, ids, bs, REF)
        lang, qgs, _ = blind_score(pts)
        # Keep top 1 per board if > 11 or top qg > -3.5
        jl = int(np.argmax(lang)); jq = int(np.argmax(qgs))
        if lang[jl] >= 12.0 or desc == 'base':
            top_lx_l.append((float(lang[jl]), float(qgs[jl]), ring, rank.display(jl), desc, rank.strpt(pts[jl]), machine.plugs(b_arr)))
        if qgs[jq] >= -3.8 or desc == 'base':
            top_lx_q.append((float(qgs[jq]), float(lang[jq]), ring, rank.display(jq), desc, rank.strpt(pts[jq]), machine.plugs(b_arr)))
print(f'  done in {time.time()-t0:.1f}s')
top_lx_l.sort(reverse=True); top_lx_q.sort(reverse=True)
print('  Top 10 by lang:')
for row in top_lx_l[:10]:
    print(f'    lang={row[0]:6.2f} qg={row[1]:5.2f} {row[2]}/{row[3]} {row[4]:14s} {row[5]} | {row[6]}')
print('  Top 10 by torognes quadgrams:')
for row in top_lx_q[:10]:
    print(f'    qg={row[0]:5.2f} lang={row[1]:6.2f} {row[2]}/{row[3]} {row[4]:14s} {row[5]} | {row[6]}')
