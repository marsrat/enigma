import sys, pathlib, collections
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
import numpy as np
import machine, peer, rank

MORSE = {
    'A':'.-','B':'-...','C':'-.-.','D':'-..','E':'.','F':'..-.','G':'--.','H':'....',
    'I':'..','J':'.---','K':'-.-','L':'.-..','M':'--','N':'-.','O':'---','P':'.--.',
    'Q':'--.-','R':'.-.','S':'...','T':'-','U':'..-','V':'...-','W':'.--','X':'-..-',
    'Y':'-.--','Z':'--..'
}
def mdist(a, b):
    s, t = MORSE[a], MORSE[b]
    dp = list(range(len(t) + 1))
    for i, c1 in enumerate(s, 1):
        ndp = [i] + [0] * len(t)
        for j, c2 in enumerate(t, 1):
            ndp[j] = min(dp[j] + 1, ndp[j - 1] + 1, dp[j - 1] + (c1 != c2))
        dp = ndp
    return dp[-1]

w = '142'
pl = 'BZ CH EW GT IY JO LX MQ PU RV'
core0 = np.array(machine.num('IMI'), 'i4')
displays = np.arange(17576, dtype='i4')
dims = np.array([676, 26, 1], 'i4')
rings = np.array([(np.array(machine.step(w, machine.num(rank.display(t)))) - core0) % 26 for t in displays], dtype='i4') @ dims
bs = np.tile(np.array(machine.board(pl), 'u1'), (17576, 1))

# Group display indices by m_steps[0] (and full m_steps)
groups = collections.defaultdict(list)
msteps_of = {}
for j in range(17576):
    p = [j // 676, j // 26 % 26, j % 26]
    m0 = p[1]
    ms = []
    for k in range(50):
        p = machine.step(w, p)
        if p[1] != m0:
            ms.append(k + 1)
            m0 = p[1]
    t = tuple(ms)
    msteps_of[j] = t
    if ms:
        groups[ms[0]].append(j)

r_opts = [c for c in sorted(MORSE) if mdist('R', c) <= 1]
g_opts = [c for c in sorted(MORSE) if mdist('G', c) <= 1]
n_opts = [c for c in sorted(MORSE) if mdist('N', c) <= 1]
print(f'R mdist<=1 ({len(r_opts)}): {r_opts}')
print(f'G mdist<=1 ({len(g_opts)}): {g_opts}')
print(f'N mdist<=1 ({len(n_opts)}): {n_opts}')
print('Total RGN\' triples (each letter mdist<=1):', len(r_opts) * len(g_opts) * len(n_opts))
print('Single-letter mdist=1 RGN\' count:', (len(r_opts) - 1) + (len(g_opts) - 1) + (len(n_opts) - 1))

# Vectorized across ALL 17576 IMI starts using peer.decodeind!
exact_hits = collections.defaultdict(list)
single_hits = collections.defaultdict(list)
multi_hits = collections.defaultdict(list)

for rc in r_opts:
    for gc in g_opts:
        for nc in n_opts:
            g_str = rc + gc + nc
            d_vec = (mdist('R', rc), mdist('G', gc), mdist('N', nc))
            n_ch = sum(x > 0 for x in d_vec)
            h = peer.decodeind(w, rings, bs, g_str + ' KUI', 'B')
            eq = np.flatnonzero(h == displays)
            for j in eq:
                j = int(j)
                ms = msteps_of[j]
                if not ms:
                    continue
                ms0 = ms[0]
                if ms0 not in (18, 19, 20):
                    continue
                r_str = rank.display(int(rings[j]))
                st = rank.display(j)
                # independent verify with machine.crypt
                assert machine.crypt(w, r_str, g_str, pl, 'KUI') == st
                assert machine.crypt(w, r_str, g_str, pl, st) == 'KUI'
                rec = (sum(d_vec), n_ch, g_str, d_vec, r_str, st, list(ms))
                if n_ch == 0:
                    exact_hits[ms0].append(rec)
                elif n_ch == 1:
                    single_hits[ms0].append(rec)
                else:
                    multi_hits[ms0].append(rec)

for lbl, ms0 in [('q=16 (m_step[0]=18)', 18), ('q=17 (m_step[0]=19)', 19), ('q=18 (m_step[0]=20)', 20)]:
    print(f'\n=== {lbl} ({len(groups[ms0])} IMI starts) ===')
    print(f'  Exact RGN -> KUI: {len(exact_hits[ms0])}')
    for row in sorted(exact_hits[ms0]):
        print('   ', row)
    print(f'  1-letter mdist=1 RGN typo (KUI exact): {len(single_hits[ms0])}')
    for row in sorted(single_hits[ms0]):
        print('   ', row)
    print(f'  2-3 letter (each mdist<=1) RGN typos (KUI exact): {len(multi_hits[ms0])}')
    for row in sorted(multi_hits[ms0])[:25]:
        print('   ', row)

# Also compute expected number of random matches per q!
# For each g_str, 650 IMI starts out of 17576 => expected = 650/17576 per g_str!
print(f'\nNull expectation per q: 1-letter (27 triples) = {27*650/17576:.2f}; multi (962 triples) = {962*650/17576:.2f}')
# Also check specifically m_steps == [20, 46] (non-double-step) vs [20, 21, 46] vs [20, 46, 47] on q=18!
# And check exact KUI with ground RGN' in ANY 1-letter substitution (mdist=any) on q=18, just to know!
any1 = []
for pos in range(3):
    for c in 'ABCDEFGHIJKLMNOPQRSTUVWXYZ':
        if c == 'RGN'[pos]:
            continue
        g_str = 'RGN'[:pos] + c + 'RGN'[pos + 1:]
        h = peer.decodeind(w, rings, bs, g_str + ' KUI', 'B')
        for j in np.flatnonzero(h == displays):
            j = int(j)
            ms = msteps_of[j]
            if ms and ms[0] == 20:
                d = mdist('RGN'[pos], c)
                any1.append((d, pos + 1, 'RGN'[pos] + '->' + c, g_str, rank.display(int(rings[j])), rank.display(j), list(ms)))
print(f'\nq=18 ALL 1-letter RGN substitutions (any mdist, KUI exact): {len(any1)}')
for row in sorted(any1):
    print('   ', row)
