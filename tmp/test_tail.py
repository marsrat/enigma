import sys, pathlib, json, itertools
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / 'src'))
import machine, paths
from enigma.machine import EnigmaMachine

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

def mnb(c, d=1):
    return [x for x in sorted(MORSE) if mdist(c, x) <= d]

ROOT = pathlib.Path(__file__).resolve().parents[1]
ct = machine.messages()['KLJBO']['ct']
w = '142'
pl = 'BZ CH EW GT IY JO LX MQ PU RV'
b = machine.board(pl)
scr = paths.scrambler(w, 'B').reshape(676, 26, 26)

endings = {
    'PS','RPS','RP','RPSX','PSX','XQU','QUX','XQUX','QUEX','XIB','IBX','XIBX',
    'XAK','AKX','XAKX','AKIB','IB','AK','ABT','XABT','KDO','XKDO','DIV','XDIV',
    'END','ENDE','XEND','XEN','SCHL','SOF','SOFORT','MELD','MELDEN','FRAGE',
    'QUEL','QUELLE','QUDIV','QUABT','QU','XXX','XX','XOX','XQX','BTA','BERTA',
    'ARSK','SK','AR','OK','JA','NEIN','NIQT','SEQS','FUENF','ROEM','KORP','KORPS',
    'EINS','ZWO','DREI','VIER','UHR','KR','BL','GEZ','VON','AN','IA','IC','ID',
    'QIX','QEX','XAX','XEX','XUX','XRX','XBX','XCX','XDX','XFX','XGX','XHX',
    'XJX','XKX','XLX','XMX','XNX','XPX','XSX','XTX','XVX','XWX','XYX','XZX',
    'HKO','AKO','BKO','RKO','OKH','AOK','PZG','PGR','ARM','MOT','INF','ART','PION',
    'NACH','SANI','VERP','MUN','BETR','QUART','GENKDO','GKD','GKDO','STAB','FUEH',
    'FUE','CHEF','OP','QUN','QUA','QUR','QUS','QUT','XQT','XQR',
    'RPSK','PSAK','PSIB','PSQU','RPSA','RPSI','RPSQ',
}

controls = json.loads((ROOT / 'data/controls.json').read_text())
ctrl_ends = {}
for k, v in controls.items():
    p = v['pt'].replace('-', '')
    for L in range(2, 7):
        if len(p) >= L:
            ctrl_ends.setdefault(p[-L:], []).append(k)

print('All 69 control 4-letter endings (unique):', len({k for k in ctrl_ends if len(k) == 4}))
print('Sample 3-4 letter endings:', sorted({k for k in ctrl_ends if len(k) in (3, 4)})[:45])
# Also specifically list endings from July 1-15 controls!
print('July 1-15 control endings (last 10 chars):')
for k, v in sorted(controls.items()):
    dt = v.get('date', '')
    if dt.endswith('07.1941') and int(dt[:2]) <= 15:
        print(f'  {dt} {k} ({v.get("ind","")}) len={len(v["pt"])}: ...{v["pt"][-18:]}')

fw = set((ROOT / 'data/fieldwords.txt').read_text().upper().split())
va = set()
for line in (ROOT / 'sources/jbiyh/data/vocab_all.txt').read_text(encoding='utf-8').splitlines():
    if line.strip():
        wd, n = line.split()
        if int(n) >= 200 or wd.isupper():
            s = wd.upper().replace('Ü', 'UE').replace('Ö', 'OE').replace('Ä', 'AE')
            va.add(s)
            va.add(s.replace('CH', 'Q'))

def dec_one(z, ch, p0):
    if ch == '-':
        return '-'
    l, m, rv = z[p0]
    return machine.ABC[b[scr[l * 26 + m][rv][b[machine.ABC.index(ch)]]]]

def check_variant(tag, r, st, drop1b):
    drop0 = {x - 1 for x in drop1b}
    orig_pos = [i + 1 for i in range(len(ct)) if i not in drop0]
    t = ''.join(ct[i] for i in range(len(ct)) if i not in drop0)
    z = list(machine.path(w, r, st, len(t)))
    base_pt = ''.join(dec_one(z, c, i) for i, c in enumerate(t))
    m_ext = EnigmaMachine.from_key_sheet(rotors='I IV II', reflector='B', ring_settings=machine.num(r), plugboard_settings=pl)
    m_ext.set_display(st)
    ext_pt = ''.join(m_ext.key_press(c) if c != '-' else (m_ext.key_press('A') and '-') for c in t)
    assert ext_pt == base_pt
    tail_start = orig_pos.index(35)
    print(f'\n=== {tag} drop={drop1b} (len={len(t)}) ===')
    print(f'  34..end: {base_pt[tail_start - 1:]}   (orig pos: {orig_pos[tail_start - 1:]})')

    # 1. All single Morse-1 edits on orig 38(Y), 46(A), 48(U), 49(V), 50(V)
    print('  -- Single mdist=1 edits on 38:Y, 46:A, 48:U, 49:V, 50:V --')
    for op in [38, 46, 48, 49, 50]:
        idx = orig_pos.index(op)
        ch = t[idx]
        items = []
        for nc in mnb(ch, 1):
            if nc == ch:
                continue
            dp = dec_one(z, nc, idx)
            alt = base_pt[:idx] + dp + base_pt[idx + 1:]
            tail = alt[tail_start - 1:]
            flags = []
            after_ar = tail[tail.index('AR') + 2:] if 'AR' in tail else tail
            for pat in ['RPS', 'PS', 'RP', 'XQU', 'QUX', 'XIB', 'XAK', 'ABT', 'KDO', 'END', 'DIV', 'ARSK', 'XX']:
                if pat in after_ar:
                    flags.append(pat)
            if dp == 'X' and op in (46, 48, 49, 50):
                flags.append(f'X@{op}')
            if dp == 'P' and op == 46:
                flags.append('P@46')
            if dp in ('S', 'Q', 'X') and op == 38:
                flags.append(f'{dp}@38')
            clean_end = after_ar.replace('-', '')
            for L in (4, 3):
                if len(clean_end) >= L and clean_end[-L:] in ctrl_ends:
                    flags.append('end:' + clean_end[-L:])
            if flags:
                items.append(f'*{nc}({base_pt[idx]}->{dp})[{",".join(flags)}]=> {tail}')
            else:
                items.append(f'{nc}({dp})')
        flagged = [x for x in items if x.startswith('*')]
        plain = [x for x in items if not x.startswith('*')]
        print(f'    {op}({ch}->{base_pt[idx]}): ' + ' '.join(plain))
        for fx in flagged:
            print(f'      {fx}')

    # 2. Check all multi-letter mdist<=1 combos on (46,48,49,50) (cost 1..3)
    idxs = [orig_pos.index(op) for op in (46, 48, 49, 50)]
    opts = [[(nc, dec_one(z, nc, idx), mdist(t[idx], nc)) for nc in mnb(t[idx], 1)] for idx in idxs]
    s_from = orig_pos.index(44)  # starts at orig 44 (K)
    rel_pos = [i - s_from for i in idxs]
    hits = []
    for c46, c48, c49, c50 in itertools.product(*opts):
        cost = c46[2] + c48[2] + c49[2] + c50[2]
        if cost == 0 or cost > 3:
            continue
        d4 = c46[1] + c48[1] + c49[1] + c50[1]
        d3 = c48[1] + c49[1] + c50[1]
        arr = list(base_pt[s_from:])
        for rp, ch_d in zip(rel_pos, d4):
            arr[rp] = ch_d
        suf = ''.join(arr)
        after_mko = suf[suf.index('MKO') + 3:] if 'MKO' in suf else suf
        reasons = []
        if 'RPS' in after_mko or 'PS' in after_mko or 'P-S' in after_mko or 'RP-' in after_mko:
            reasons.append('PS/RP')
        if after_mko.startswith('RPS') or after_mko.startswith('PS'):
            reasons.append('EXACT-RPS/PS')
        if d3 in endings:
            reasons.append('end:' + d3)
        if d3 in ctrl_ends:
            reasons.append('ctrl3:' + d3 + '(' + ','.join(ctrl_ends[d3][:2]) + ')')
        if d4 in endings or d4 in ctrl_ends:
            reasons.append('end4:' + d4)
        if d3 in fw and len(d3) == 3:
            reasons.append('fw:' + d3)
        if d4 in fw or d4 in va:
            reasons.append('lex4:' + d4)
        # X-callsign or X-ending patterns
        if len(d3) == 3 and (
            (d3[0] == 'X' and d3[1:] in ('AK','IB','QU','AB','KD','DV','AR','SK','EN','SO','FO','RO','FU','XX','OK','JA','KR','BL','OP','IA','IC','ID','PS','RP')) or
            (d3[2] == 'X' and d3[:2] in ('PS','RP','AK','IB','QU','AB','KD','EN','AR','SK','XX','OK','JA','KR','OP','IA','IC','ID','SE','SO'))
        ):
            reasons.append('X-sig:' + d3)
        # Also specifically report ANY '46=P' or '46=R' or '46=S'
        if c46[1] == 'P':
            reasons.append('46=P')
        if reasons:
            pri = 0
            if any(k in r for r in reasons for k in ('EXACT-RPS/PS', 'end4:', 'X-sig:', 'ctrl3:')):
                pri = 3
            elif any(k in r for r in reasons for k in ('PS/RP', 'end:', 'lex4:')):
                pri = 2
            elif '46=P' in reasons:
                pri = 1
            if pri >= 2 or (pri >= 1 and cost <= 2):
                hits.append((-pri, cost, suf, d4, c46[0] + c48[0] + c49[0] + c50[0], reasons))
    hits.sort()
    seen = set()
    print(f'  -- Notable multi mdist<=1 combos on 46,48-50 (cost<=3): {len(hits)} total --')
    shown = 0
    for npri, cost, suf, d4, c4, reasons in hits:
        if (suf, cost) in seen:
            continue
        seen.add((suf, cost))
        print(f'    cost={cost} ct={c4} suf={suf:10s} {reasons}')
        shown += 1
        if shown >= 15:
            break

    # 3. Minimum mdist for 46(A)->P,R,S and 38(Y)->S,Q,X,C
    i38 = orig_pos.index(38)
    print('  -- Min mdist targets --')
    for lbl, idx, tgts in [('46(A)', idxs[0], 'PRSX'), ('38(Y)', i38, 'SQXCZ')]:
        ch = t[idx]
        parts = []
        for tgt in tgts:
            bd, bc = min((mdist(ch, nc), nc) for nc in MORSE if dec_one(z, nc, idx) == tgt)
            parts.append(f'{tgt}:d={bd}({bc})')
        print(f'    {lbl}->{", ".join(parts)}')

for tag, r, st in [('q16 PJG/XVN', 'PJG', 'XVN'), ('q17 QVF/YHM', 'QVF', 'YHM'), ('q18 XGE/FSL', 'XGE', 'FSL')]:
    for dr in ([41], [41, 45], [41, 47], [41, 45, 47]):
        check_variant(tag, r, st, dr)
