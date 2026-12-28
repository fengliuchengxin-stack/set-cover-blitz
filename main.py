import sys


def max_matching(n, edges):
    """Exact maximum cardinality matching (Edmonds' Blossom algorithm).
    n: number of vertices (0..n-1)
    edges: list of (u, v) pairs with 0 <= u < v < n.
    Returns size of maximum matching.
    """
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)

    match = [-1] * n
    p = [-1] * n
    base = list(range(n))
    used = [False] * n
    blossom = [False] * n

    def lca(a, b):
        in_path = [False] * n
        while True:
            a = base[a]
            in_path[a] = True
            if match[a] == -1:
                break
            a = p[match[a]]
        while True:
            b = base[b]
            if in_path[b]:
                return b
            b = p[match[b]]

    def mark_path(v, b, children):
        while base[v] != b:
            blossom[base[v]] = blossom[base[match[v]]] = True
            p[v] = children
            children = match[v]
            v = p[match[v]]

    def find_path(root):
        for i in range(n):
            used[i] = False
            p[i] = -1
            base[i] = i
        used[root] = True
        q = [root]
        head = 0
        while head < len(q):
            v = q[head]
            head += 1
            for to in adj[v]:
                if base[v] == base[to] or match[v] == to:
                    continue
                if to == root or (match[to] != -1 and p[match[to]] != -1):
                    curbase = lca(v, to)
                    for i in range(n):
                        blossom[i] = False
                    mark_path(v, curbase, to)
                    mark_path(to, curbase, v)
                    for i in range(n):
                        if blossom[base[i]]:
                            base[i] = curbase
                            if not used[i]:
                                used[i] = True
                                q.append(i)
                elif p[to] == -1:
                    p[to] = v
                    if match[to] == -1:
                        return to
                    to2 = match[to]
                    used[to2] = True
                    q.append(to2)
        return -1

    for i in range(n):
        if match[i] == -1:
            for j in adj[i]:
                if match[j] == -1:
                    match[i] = j
                    match[j] = i
                    break

    for i in range(n):
        if match[i] == -1:
            v = find_path(i)
            while v != -1:
                pv = p[v]
                ppv = match[pv]
                match[v] = pv
                match[pv] = v
                v = ppv

    return sum(1 for x in match if x != -1) // 2


def reduce_instance(u, sets):
    """Apply exact reductions (forced sets, row dominance, column dominance) to fixed point.
    Returns (fixed_count, new_u, reduced_sets) or None if infeasible.
    """
    full_orig = (1 << u) - 1
    rem_mask = full_orig
    fixed = 0

    cur = []
    seen = set()
    for s in sets:
        s &= rem_mask
        if s and s not in seen:
            seen.add(s)
            cur.append(s)

    while rem_mask:
        union_all = 0
        for s in cur:
            union_all |= s
        if (union_all & rem_mask) != rem_mask:
            return None

        changed = False

        # Row dominance (remove subsets of other sets) with kept_union fast filter
        cur.sort(key=int.bit_count, reverse=True)
        kept = []
        kept_union = 0
        for s in cur:
            s &= rem_mask
            if not s:
                changed = True
                continue
            if (s & kept_union) == s:
                dominated = False
                for k in kept:
                    if (s & k) == s:
                        dominated = True
                        break
                if dominated:
                    changed = True
                    continue
            kept.append(s)
            kept_union |= s
        cur = kept

        if cur and cur[0] == rem_mask:
            return fixed + 1, 0, []

        # Build element -> covering set bitmask by iterating set bits
        elem_cov = [0] * u
        for idx, s in enumerate(cur):
            bit = 1 << idx
            r = s
            while r:
                lsb = r & -r
                r ^= lsb
                elem_cov[lsb.bit_length() - 1] |= bit

        # Forced sets (elements covered by only 1 set)
        forced_idx = 0
        r = rem_mask
        while r:
            lsb = r & -r
            r ^= lsb
            cov = elem_cov[lsb.bit_length() - 1]
            if cov == 0:
                return None
            if (cov & (cov - 1)) == 0:
                forced_idx |= cov

        if forced_idx:
            fixed += forced_idx.bit_count()
            f = forced_idx
            while f:
                lsb = f & -f
                f ^= lsb
                rem_mask &= full_orig ^ cur[lsb.bit_length() - 1]
            cur = [s & rem_mask for idx, s in enumerate(cur) if not (forced_idx & (1 << idx)) and (s & rem_mask)]
            continue

        # Column dominance (if cov(e1) is subset of cov(e2), e2 is redundant)
        e_list = []
        r = rem_mask
        while r:
            lsb = r & -r
            r ^= lsb
            cov = elem_cov[lsb.bit_length() - 1]
            e_list.append((cov.bit_count(), lsb, cov))
        e_list.sort()

        kept_covs = []
        new_rem = rem_mask
        for _, ebit, c in e_list:
            dom = False
            for kc in kept_covs:
                if (kc & c) == kc:
                    dom = True
                    break
            if dom:
                new_rem ^= ebit
                changed = True
            else:
                kept_covs.append(c)

        if new_rem != rem_mask:
            rem_mask = new_rem
            cur = [s & rem_mask for s in cur if s & rem_mask]

        if not changed:
            break

    if not rem_mask:
        return fixed, 0, []

    if rem_mask == full_orig:
        return fixed, u, cur

    elem_bits = []
    r = rem_mask
    while r:
        lsb = r & -r
        r ^= lsb
        elem_bits.append(lsb)

    new_sets = []
    seen = set()
    for s in cur:
        ns = 0
        for new_i, old_bit in enumerate(elem_bits):
            if s & old_bit:
                ns |= 1 << new_i
        if ns and ns not in seen:
            seen.add(ns)
            new_sets.append(ns)

    return fixed, len(elem_bits), new_sets


def decompose_components(u, sets):
    """Split reduced instance (0..u-1, sets) into connected components."""
    elem_sets = [0] * u
    for idx, s in enumerate(sets):
        bit = 1 << idx
        r = s
        while r:
            lsb = r & -r
            r ^= lsb
            elem_sets[lsb.bit_length() - 1] |= bit

    full = (1 << u) - 1
    rem_e = full
    comps = []
    while rem_e:
        seed = rem_e & -rem_e
        comp_e = seed
        comp_s = 0
        frontier_e = seed
        while frontier_e:
            new_s = 0
            fe = frontier_e
            while fe:
                lsb = fe & -fe
                fe ^= lsb
                new_s |= elem_sets[lsb.bit_length() - 1]
            new_s &= ~comp_s
            comp_s |= new_s
            new_e = 0
            fs = new_s
            while fs:
                lsb = fs & -fs
                fs ^= lsb
                new_e |= sets[lsb.bit_length() - 1]
            frontier_e = new_e & ~comp_e
            comp_e |= frontier_e

        if comp_e == full:
            return [(u, sets)]

        rem_e &= ~comp_e
        ebits = []
        ce = comp_e
        while ce:
            lsb = ce & -ce
            ce ^= lsb
            ebits.append(lsb)
        csets = []
        cs = comp_s
        while cs:
            lsb = cs & -cs
            cs ^= lsb
            old_s = sets[lsb.bit_length() - 1]
            ns = 0
            for ni, ob in enumerate(ebits):
                if old_s & ob:
                    ns |= 1 << ni
            csets.append(ns)
        comps.append((len(ebits), csets))
    return comps


def prune_solution(full_mask, chosen, sets):
    """Greedily drop any redundant set from a valid cover."""
    chosen = list(chosen)
    i = len(chosen) - 1
    while i >= 0:
        union_without = 0
        for j, idx in enumerate(chosen):
            if j != i:
                union_without |= sets[idx]
        if union_without == full_mask:
            chosen.pop(i)
        i -= 1
    return len(chosen)


def greedy_upper_bound(u, sets, inv_sets, elem_sets, lb_hint):
    full = (1 << u) - 1
    m = len(sets)
    best = m

    # Strategy 1: Standard greedy (max newly covered)
    rem = full
    chosen = []
    while rem:
        bi = -1
        bc = 0
        for i in range(m):
            c = (sets[i] & rem).bit_count()
            if c > bc:
                bc = c
                bi = i
        chosen.append(bi)
        rem &= inv_sets[bi]
    b = prune_solution(full, chosen, sets)
    if b < best:
        best = b
        if best <= lb_hint:
            return best

    # Strategy 2: Min-frequency element greedy
    rem = full
    avail = (1 << m) - 1
    chosen = []
    while rem:
        min_f = m + 1
        best_cov = 0
        r = rem
        while r:
            lsb = r & -r
            r ^= lsb
            cov = elem_sets[lsb.bit_length() - 1] & avail
            f = cov.bit_count()
            if f < min_f:
                min_f = f
                best_cov = cov
                if f == 1:
                    break
        bi = -1
        bc = 0
        c = best_cov
        while c:
            lsb = c & -c
            c ^= lsb
            idx = lsb.bit_length() - 1
            cnt = (sets[idx] & rem).bit_count()
            if cnt > bc:
                bc = cnt
                bi = idx
        chosen.append(bi)
        avail ^= 1 << bi
        rem &= inv_sets[bi]
    b = prune_solution(full, chosen, sets)
    if b < best:
        best = b
        if best <= lb_hint:
            return best

    # Strategy 3: Weighted greedy (sum 1/freq(e) over newly covered elements)
    rem = full
    chosen = []
    weights = [1.0 / (elem_sets[e].bit_count() or 1) for e in range(u)]
    while rem:
        bi = -1
        bw = -1.0
        for i in range(m):
            s = sets[i] & rem
            if not s:
                continue
            w = 0.0
            while s:
                lsb = s & -s
                s ^= lsb
                w += weights[lsb.bit_length() - 1]
            if w > bw:
                bw = w
                bi = i
        chosen.append(bi)
        rem &= inv_sets[bi]
    b = prune_solution(full, chosen, sets)
    if b < best:
        best = b

    return best


SCALE = 2520  # lcm(1..10)
LP_SCALE = 1000000000  # 1e9 for exact integer weak-duality certificate
LP_TRIGGER_NODES = 600


def dual_lp_simplex(u, sets, max_pivots=400):
    """Solve Dual LP: max sum(y) s.t. A^T y <= 1, y >= 0 (trivial BFS y=0, s=1).
    Certifies lower bound and reduced costs in 100% EXACT integer arithmetic
    via weak LP duality: IP_OPT >= ceil(sum(y_int) / max_load).

    Returns (exact_lb, sum_y, max_load, loads, primal_x).
    """
    m = len(sets)
    if u == 0 or m == 0:
        return 0, 0, 1, [0] * m, None

    nb_vars = list(range(u))
    b_vars = [u + i for i in range(m)]
    tab = [[1.0 if (s & (1 << e)) else 0.0 for e in range(u)] for s in sets]
    rhs = [1.0] * m
    obj = [1.0] * u

    EPS = 1e-9
    NEG_EPS = -1e-9
    pivots = 0
    optimal = False

    while pivots < max_pivots:
        best_c = -1
        best_val = EPS
        for j in range(u):
            v = obj[j]
            if v > best_val:
                best_val = v
                best_c = j
        if best_c == -1:
            optimal = True
            break

        best_r = -1
        best_ratio = 1e300
        for i in range(m):
            a = tab[i][best_c]
            if a > EPS:
                ratio = rhs[i] / a
                if ratio < best_ratio:
                    best_ratio = ratio
                    best_r = i
        if best_r == -1:
            break

        pivots += 1
        prow = tab[best_r]
        inv_p = 1.0 / prow[best_c]
        nz_cols = []
        for j in range(u):
            if j == best_c:
                continue
            v = prow[j] * inv_p
            prow[j] = v
            if v > EPS or v < NEG_EPS:
                nz_cols.append(j)
        prow[best_c] = inv_p
        prhs = rhs[best_r] * inv_p
        rhs[best_r] = prhs

        for i in range(m):
            if i == best_r:
                continue
            row = tab[i]
            f = row[best_c]
            if f > EPS or f < NEG_EPS:
                nr = rhs[i] - f * prhs
                rhs[i] = 0.0 if -1e-10 < nr < 0.0 else nr
                for j in nz_cols:
                    row[j] -= f * prow[j]
                row[best_c] = -f * inv_p

        f = obj[best_c]
        for j in nz_cols:
            obj[j] -= f * prow[j]
        obj[best_c] = -f * inv_p

        nb_vars[best_c], b_vars[best_r] = b_vars[best_r], nb_vars[best_c]

    # Exact integer weak-duality certificate
    y_int = [0] * u
    for i in range(m):
        vid = b_vars[i]
        if vid < u:
            val = rhs[i]
            if val > 0.0:
                y_int[vid] = int(val * LP_SCALE + 0.5)
    sum_y = sum(y_int)
    loads = [0] * m
    max_load = 0
    for i, s in enumerate(sets):
        ld = 0
        r = s
        while r:
            lsb = r & -r
            r ^= lsb
            ld += y_int[lsb.bit_length() - 1]
        loads[i] = ld
        if ld > max_load:
            max_load = ld

    if max_load == 0:
        return 0, 0, 1, loads, None

    lb_val = (sum_y + max_load - 1) // max_load
    primal_x = None
    if optimal:
        primal_x = [0.0] * m
        for j in range(u):
            vid = nb_vars[j]
            if vid >= u:
                xv = -obj[j]
                if xv > 0.0:
                    primal_x[vid - u] = xv
    return lb_val, sum_y, max_load, loads, primal_x


def lp_rounding_ub(u, sets, inv_sets, primal_x):
    """Build a valid integer cover guided by LP primal_x values, then prune redundancies."""
    full = (1 << u) - 1
    m = len(sets)
    rem = full
    chosen = []
    order = sorted(range(m), key=lambda i: primal_x[i], reverse=True)
    for i in order:
        if not rem:
            break
        if primal_x[i] <= 1e-9:
            break
        if sets[i] & rem:
            chosen.append(i)
            rem &= inv_sets[i]
    while rem:
        bi = -1
        bc = 0
        for i in range(m):
            c = (sets[i] & rem).bit_count()
            if c > bc:
                bc = c
                bi = i
        chosen.append(bi)
        rem &= inv_sets[bi]
    return prune_solution(full, chosen, sets)


def solve_component(u, sets):
    m = len(sets)
    if u == 0:
        return 0
    if m == 1:
        return 1

    # Exact polynomial solver for graph edge cover (every reduced set has size 2)
    all_le_2 = True
    for s in sets:
        if s.bit_count() > 2:
            all_le_2 = False
            break
    if all_le_2:
        edges = []
        for s in sets:
            lsb1 = s & -s
            v1 = lsb1.bit_length() - 1
            v2 = (s ^ lsb1).bit_length() - 1
            edges.append((v1, v2))
        return u - max_matching(u, edges)

    # Sort sets descending by size for better ordering / pruning
    sets = tuple(sorted(sets, key=int.bit_count, reverse=True))
    full_mask = (1 << u) - 1
    inv_sets = tuple(full_mask ^ s for s in sets)
    set_bits = tuple(1 << i for i in range(m))
    all_avail = (1 << m) - 1
    global_max_s = sets[0].bit_count()

    elem_sets_list = [0] * u
    for idx, s in enumerate(sets):
        bit = set_bits[idx]
        r = s
        while r:
            lsb = r & -r
            r ^= lsb
            elem_sets_list[lsb.bit_length() - 1] |= bit
    elem_sets = tuple(elem_sets_list)

    # Reusable arrays (zero per-node allocation)
    slack = [0] * m
    degs = [0] * m
    eff_sz = [0] * m
    elem_freq_arr = [0] * u
    inv_freq = tuple([0.0] + [1.0 / i for i in range(1, m + 1)])

    def dual_lb_and_filter(rem, avail, eff_list, elem_freqs, budget_limit):
        """Integer dual water-filling + greedy dual cleanup + reduced-cost filtering."""
        for _, _, idx, _ in eff_list:
            slack[idx] = SCALE

        dual_sum = 0
        a = rem
        limit_scaled = budget_limit * SCALE if budget_limit is not None else -1

        while a:
            min_q = SCALE + 1
            for _, _, idx, eff in eff_list:
                d = (eff & a).bit_count()
                degs[idx] = d
                if d:
                    q = slack[idx] // d
                    if q < min_q:
                        min_q = q
            if min_q == 0:
                for _, _, idx, eff in eff_list:
                    d = degs[idx]
                    if d and slack[idx] < d:
                        a &= full_mask ^ eff
            elif min_q > SCALE:
                break
            else:
                dual_sum += min_q * a.bit_count()
                if limit_scaled >= 0 and dual_sum > limit_scaled:
                    return (dual_sum + SCALE - 1) // SCALE, 0
                for _, _, idx, _ in eff_list:
                    d = degs[idx]
                    if d:
                        slack[idx] -= min_q * d

        for _, _, cov in elem_freqs:
            ms = SCALE
            c = cov
            while c:
                lsb = c & -c
                c ^= lsb
                sv = slack[lsb.bit_length() - 1]
                if sv < ms:
                    ms = sv
                    if ms == 0:
                        break
            if ms:
                dual_sum += ms
                if limit_scaled >= 0 and dual_sum > limit_scaled:
                    return (dual_sum + SCALE - 1) // SCALE, 0
                c = cov
                while c:
                    lsb = c & -c
                    c ^= lsb
                    slack[lsb.bit_length() - 1] -= ms

        lb_val = (dual_sum + SCALE - 1) // SCALE
        if limit_scaled >= 0:
            gap = limit_scaled - dual_sum
            if gap < 0:
                return lb_val, 0
            new_avail = 0
            for _, bit, idx, _ in eff_list:
                if slack[idx] <= gap:
                    new_avail |= bit
            return lb_val, new_avail
        return lb_val, avail

    # Initial fast lower bounds
    lb = (u + global_max_s - 1) // global_max_s

    init_eff = [(s.bit_count(), set_bits[i], i, s) for i, s in enumerate(sets)]
    init_ef = [(elem_sets[e].bit_count(), 1 << e, elem_sets[e]) for e in range(u)]
    init_ef.sort()

    blocked = 0
    lb_pack = 0
    for _, ebit, cov in init_ef:
        if not (blocked & ebit):
            lb_pack += 1
            c = cov
            while c:
                lsb = c & -c
                c ^= lsb
                blocked |= sets[lsb.bit_length() - 1]
    if lb_pack > lb:
        lb = lb_pack

    lb_dual, _ = dual_lb_and_filter(full_mask, all_avail, init_eff, init_ef, None)
    if lb_dual > lb:
        lb = lb_dual

    ub = greedy_upper_bound(u, sets, inv_sets, elem_sets, lb)
    if lb >= ub:
        return ub

    lp_done = False
    nodes_left = LP_TRIGGER_NODES

    def can_cover(rem, avail, budget):
        nonlocal nodes_left
        if not lp_done:
            nodes_left -= 1
            if nodes_left <= 0:
                return None

        while True:
            if rem == 0:
                return True
            if budget == 0:
                return False

            # Propagation loop: dead ends, forced sets, MRV element
            forced = 0
            min_freq = m + 1
            best_e_sets = 0
            r = rem
            while r:
                lsb = r & -r
                r ^= lsb
                e = lsb.bit_length() - 1
                c = elem_sets[e] & avail
                if not c:
                    return False
                cnt = c.bit_count()
                elem_freq_arr[e] = cnt
                if cnt == 1:
                    forced |= c
                elif cnt < min_freq:
                    min_freq = cnt
                    best_e_sets = c

            if forced:
                f_cnt = forced.bit_count()
                if f_cnt > budget:
                    return False
                f = forced
                while f:
                    lsb = f & -f
                    f ^= lsb
                    rem &= inv_sets[lsb.bit_length() - 1]
                avail ^= forced
                budget -= f_cnt
                continue

            if avail.bit_count() <= budget:
                return True

            if budget == 1:
                c = best_e_sets
                while c:
                    lsb = c & -c
                    c ^= lsb
                    if (sets[lsb.bit_length() - 1] & rem) == rem:
                        return True
                return False

            rem_pop = rem.bit_count()

            # Fast exact budget == 2 check (no eff_list allocation needed!)
            if budget == 2:
                if rem_pop > 2 * global_max_s:
                    return False
                c1 = best_e_sets & avail
                while c1:
                    lsb1 = c1 & -c1
                    c1 ^= lsb1
                    need = rem & inv_sets[lsb1.bit_length() - 1]
                    if not need:
                        return True
                    if need.bit_count() > global_max_s:
                        continue
                    e2 = (need & -need).bit_length() - 1
                    c2 = elem_sets[e2] & avail & (all_avail ^ lsb1)
                    while c2:
                        lsb2 = c2 & -c2
                        c2 ^= lsb2
                        if (sets[lsb2.bit_length() - 1] & need) == need:
                            return True
                return False

            eff_list = []
            new_avail = 0
            max_sz = 0
            a = avail
            while a:
                lsb = a & -a
                a ^= lsb
                idx = lsb.bit_length() - 1
                eff = sets[idx] & rem
                if eff:
                    sz = eff.bit_count()
                    new_avail |= lsb
                    eff_list.append((sz, lsb, idx, eff))
                    if sz > max_sz:
                        max_sz = sz
            avail = new_avail

            if len(eff_list) <= budget:
                return True

            if rem_pop > budget * max_sz:
                return False

            eff_list.sort(reverse=True)

            # Exact top-capacity & minimum-allowed set size pruning
            top_bm1 = 0
            for j in range(budget - 1):
                top_bm1 += eff_list[j][0]
            if top_bm1 + eff_list[budget - 1][0] < rem_pop:
                return False
            min_allowed = rem_pop - top_bm1
            if eff_list[-1][0] < min_allowed:
                kept_avail = 0
                for sz, bit, _, _ in eff_list:
                    if sz >= min_allowed:
                        kept_avail |= bit
                    else:
                        break
                avail = kept_avail
                continue

            # Uncovered elements sorted by frequency (pure C comparison)
            elem_freqs = []
            r = rem
            while r:
                lsb = r & -r
                r ^= lsb
                e = lsb.bit_length() - 1
                elem_freqs.append((elem_freq_arr[e], lsb, elem_sets[e] & avail))
            elem_freqs.sort()

            # Independent-element packing LB + exact tight filtering
            blocked = 0
            i_count = 0
            i_mask = 0
            best_i_sets = 0
            for _, ebit, cov in elem_freqs:
                if not (blocked & ebit):
                    if i_count == 0:
                        best_i_sets = cov
                    i_count += 1
                    if i_count > budget:
                        return False
                    i_mask |= ebit
                    c = cov
                    while c:
                        lsb = c & -c
                        c ^= lsb
                        blocked |= sets[lsb.bit_length() - 1]

            if i_count == budget:
                filtered = 0
                for _, bit, _, eff in eff_list:
                    if eff & i_mask:
                        filtered |= bit
                if filtered != avail:
                    avail = filtered
                    continue
                best_e_sets = best_i_sets

            # Fast integer dual water-filling + greedy cleanup + reduced-cost filtering
            if budget >= 4:
                dual_lb, filt_avail = dual_lb_and_filter(rem, avail, eff_list, elem_freqs, budget)
                if dual_lb > budget:
                    return False
                if filt_avail != avail:
                    avail = filt_avail
                    continue

            for sz, _, idx, _ in eff_list:
                eff_sz[idx] = sz
            break

        # Branch on minimum-frequency element (from i_mask if tight)
        c = best_e_sets & avail
        cands = []
        while c:
            lsb = c & -c
            c ^= lsb
            idx = lsb.bit_length() - 1
            eff = sets[idx] & rem
            rare = 0.0
            er = eff
            while er:
                elsb = er & -er
                er ^= elsb
                rare += inv_freq[elem_freq_arr[elsb.bit_length() - 1]]
            cands.append((eff_sz[idx], rare, idx, lsb))
        cands.sort(reverse=True)

        cur_avail = avail
        for _, _, idx, bit in cands:
            next_avail = cur_avail ^ bit
            res = can_cover(rem & inv_sets[idx], next_avail, budget - 1)
            if res is True:
                return True
            if res is None:
                return None
            cur_avail = next_avail
            check = sets[idx] & rem
            while check:
                lsb = check & -check
                check ^= lsb
                if not (elem_sets[lsb.bit_length() - 1] & cur_avail):
                    return False

        return False

    root_sum_y = 0
    root_max_load = 1
    root_loads = None

    budget = lb
    while budget < ub:
        if budget == 1:
            budget += 1
            continue
        if lp_done:
            gap = budget * root_max_load - root_sum_y
            if gap < 0:
                budget += 1
                continue
            start_avail = 0
            for i in range(m):
                if root_max_load - root_loads[i] <= gap:
                    start_avail |= set_bits[i]
        else:
            start_avail = all_avail
            nodes_left = LP_TRIGGER_NODES

        res = can_cover(full_mask, start_avail, budget)
        if res is True:
            return budget
        if res is None:
            lp_done = True
            lp_lb, root_sum_y, root_max_load, root_loads, root_x = dual_lp_simplex(u, sets)
            if root_x is not None:
                ub2 = lp_rounding_ub(u, sets, inv_sets, root_x)
                if ub2 < ub:
                    ub = ub2
            if lp_lb > budget:
                budget = lp_lb
            continue
        budget += 1
    return ub


def solve_case(u, raw_sets):
    res = reduce_instance(u, raw_sets)
    if res is None:
        return -1
    fixed, new_u, reduced_sets = res
    if new_u == 0:
        return fixed
    comps = decompose_components(new_u, reduced_sets)
    total = fixed
    for cu, csets in comps:
        total += solve_component(cu, csets)
    return total


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    it = iter(map(int, data))
    t = next(it)
    out = []
    for _ in range(t):
        u = next(it)
        m = next(it)
        sets = []
        for _ in range(m):
            k = next(it)
            mask = 0
            for _ in range(k):
                mask |= 1 << next(it)
            if mask:
                sets.append(mask)
        out.append(str(solve_case(u, sets)))
    sys.stdout.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
