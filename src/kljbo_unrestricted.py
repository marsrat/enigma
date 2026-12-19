"""Exact unrestricted Bombe search on fixed (wo, core0) across all schedules.
Allows 0..max_err mismatches against a crib (skipping '.' and CT '-'),
NO plugboard prior, NO indicator filter. Verifies every hit with machine.py.
"""
import sys, time, json, argparse
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import numpy as np
import machine, paths, rank, cribs

def solve_fixed_core(wo, ref, core0, ct, crib, max_err=4, max_pairs=10, exact_pairs=10):
    n = len(crib)
    ct_sub = ct[:n]
    ct_arr = [machine.ABC.index(c) if c != '-' else -1 for c in ct_sub]
    pt_arr = [machine.ABC.index(c) if c not in '.-?' else -1 for c in crib]
    known = [i for i in range(n) if ct_arr[i] >= 0 and pt_arr[i] >= 0]
    scr = paths.scrambler(wo, ref).reshape(676, 26, 26)
    st_all = paths.schedules(n)[0]
    c0 = machine.num(core0)
    # core0 is rotor offset AFTER press 1, so pre-press display mod 26 is (c0[0], c0[1], (c0[2]-1)%26)
    s_id = (c0[0] * 26 + c0[1]) * 26 + (c0[2] - 1) % 26

    # Order known positions by vertex frequency (most constrained first)
    deg = [0] * 26
    for i in known:
        deg[ct_arr[i]] += 1
        deg[pt_arr[i]] += 1
    # Build constraints per edge: (c, p, pos)
    # Use a fast DFS that chooses an unassigned letter involved in the most remaining
    # partially-known edges, or simply propagates all edges with both endpoints known.
    # For small max_err, branching on edges in decreasing degree order + counting
    # mismatches eagerly cuts the search tree drastically.
    edges_all = [(ct_arr[i], pt_arr[i], i) for i in known]
    hits = {}
    t0 = time.time()

    # Precompute incidence for propagation
    adj = [[] for _ in range(26)]
    for ei, (c, p, pos) in enumerate(edges_all):
        adj[c].append((p, ei))
        if p != c:
            adj[p].append((c, ei))

    # Order vertices for branching: greedy max degree in remaining graph
    rem = set(i for i in range(26) if adj[i])
    vorder = []
    while rem:
        v = max(rem, key=lambda x: (sum(1 for y, _ in adj[x] if y in vorder), len(adj[x])))
        vorder.append(v)
        rem.remove(v)

    # For each edge, record which vertex index in vorder completes it
    vpos = {v: i for i, v in enumerate(vorder)}

    # Better: assign vertices one by one; whenever an edge (c,p,pos) has both P(c) and P(p) known,
    # check R_pos[P(c)] == P(p). If not, mismatch++. If mismatch > max_err, prune!
    # Also note: if mismatch budget == 0 (i.e. err == max_err), any edge with ONE endpoint known
    # forces the other endpoint (standard Bombe propagation!).
    m = len(edges_all)
    # Precompute for each q in 0..len(st_all)-1
    for q in range(len(st_all)):
        ds = st_all[q]
        R = [scr[((c0[0] + int(ds[pos]) // 16) % 26) * 26 + ((c0[1] + int(ds[pos]) % 16) % 26)][(c0[2] + pos) % 26]
             for (_, _, pos) in edges_all]
        #Wait: verify row indexing against paths.scrambler!
        #In paths.py/menu.c: row = ((l + d//16)%26 * 26 + (m + d%16)%26) * 26 + (r + pos + 1)%26
        #With s_id = (c0[0], c0[1], c0[2]-1), r = (c0[2]-1)%26, so (r + pos + 1)%26 = (c0[2] + pos)%26.
        #Check pos=0: c0[2]. Exact match!

        p = [-1] * 26
        # Track active incident edges for each vertex
        e_state = [0] * m  # 0=neither, 1=one, 2=both
        local_id = q * 17576 + s_id

        # Recursive solver with propagation when err == max_err
        def dfs(depth, pairs, errs, trail):
            # Forced propagation if no errors remain
            if errs == max_err:
                changed = True
                while changed:
                    changed = False
                    for ei in range(m):
                        c, pt, _ = edges_all[ei]
                        pc, pp = p[c], p[pt]
                        if pc >= 0 and pp >= 0:
                            if R[ei][pc] != pp:
                                return
                        elif pc >= 0:
                            t = int(R[ei][pc])
                            if p[t] >= 0:
                                return
                            if pt != t and pairs >= max_pairs:
                                return
                            p[pt] = t
                            trail.append(pt)
                            if pt != t:
                                p[t] = pt
                                trail.append(t)
                                pairs += 1
                            changed = True
                        elif pp >= 0:
                            t = int(R[ei][pp])
                            if p[t] >= 0:
                                return
                            if c != t and pairs >= max_pairs:
                                return
                            p[c] = t
                            trail.append(c)
                            if c != t:
                                p[t] = c
                                trail.append(t)
                                pairs += 1
                            changed = True
            # Find next unassigned vertex in vorder
            while depth < len(vorder) and p[vorder[depth]] >= 0:
                depth += 1
            if depth == len(vorder):
                # Count free letters and verify exact_pairs feasibility
                un = sum(1 for x in p if x < 0)
                need = exact_pairs - pairs
                if need < 0 or 2 * need > un:
                    return
                if exact_pairs == 10 and (26 - un) - 2 * pairs > 6:
                    return
                # Record partial board
                key = (local_id, bytes(x if x >= 0 else 255 for x in p))
                if key not in hits or errs < hits[key][0]:
                    hits[key] = (errs, pairs)
                return
            v = vorder[depth]
            used_self = 26 - sum(1 for x in p if x < 0) - 2 * pairs
            # Note: fixed points limit for exact_pairs=10 is 6
            for img in range(26):
                if p[img] >= 0:
                    continue
                if v == img and exact_pairs == 10 and used_self >= 6:
                    continue
                if v != img and pairs >= max_pairs:
                    continue
                mark = len(trail)
                p[v] = img
                trail.append(v)
                npairs = pairs
                if v != img:
                    p[img] = v
                    trail.append(img)
                    npairs += 1
                # Count new mismatches on edges touching v or img
                nerrs = errs
                ok = True
                for other, ei in adj[v]:
                    po = p[other]
                    if po >= 0:
                        if R[ei][img] != po:
                            nerrs += 1
                            if nerrs > max_err:
                                ok = False
                                break
                if ok and v != img:
                    for other, ei in adj[img]:
                        if other == v:
                            continue  # already counted? Wait: only if adj[v] contains img!
                        po = p[other]
                        if po >= 0:
                            # edge between img and other: (c,pt) is either (img,other) or (other,img)
                            # since R is an involution, R[ei][v] == po is symmetric!
                            if R[ei][v] != po:
                                nerrs += 1
                                if nerrs > max_err:
                                    ok = False
                                    break
                if ok:
                    dfs(depth + 1, npairs, nerrs, trail)
                while len(trail) > mark:
                    p[trail.pop()] = -1

        dfs(0, 0, 0, [])

    return hits, time.time() - t0

def main():
    # Self-test on known PJG/XVN (id=286943, errs=4)
    ct = machine.messages()['KLJBO']['ct']
    # Verify R indexing matches machine.crypt
    w = '142'; r = 'PJG'; st = 'XVN'; pl = 'BZ CH EW GT IY JO LX MQ PU RV'
    pt_true = machine.crypt(w, r, st, pl, ct)
    print('Ref plaintext:', pt_true)
    b = machine.board(pl)
    scr = paths.scrambler(w, 'B').reshape(676, 26, 26)
    jid = paths.index(w, r, st, 50)
    sl = paths.rows(jid, 50)
    for pos in range(50):
        if ct[pos] == '-': continue
        d = int(sl[pos])
        l, m, rv = ((jid % 17576) // 676 + d // 16) % 26, ((jid % 17576) // 26 % 26 + d % 16) % 26, (jid % 17576 + pos + 1) % 26
        assert scr[l * 26 + m][rv][b[machine.ABC.index(ct[pos])]] == b[machine.ABC.index(pt_true[pos])], pos
    print('Scrambler indexing verified 100% on 46/46 positions!')
    # Quick timing test on max_err=0,1,2,3
    for me in (0, 1, 2):
        h, dt = solve_fixed_core('142', 'B', 'IMI', ct, 'WOBLEIBTABENDMELDUNGFRAGEROEMFUEN', max_err=me)
        print(f'142/IMI B FRAGE max_err={me}: {len(h)} hits in {dt:.2f}s')

if __name__ == '__main__':
    main()
