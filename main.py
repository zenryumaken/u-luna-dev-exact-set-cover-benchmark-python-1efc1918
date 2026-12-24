import os

def solve(U, masks):
    full = (1 << U) - 1
    union = 0
    for m in masks:
        union |= m
    if union != full:
        return -1
    masks = list(set(masks))
    if 0 in masks:
        masks.remove(0)
    if full in masks:
        return 1
    masks.sort(key=lambda m: -m.bit_count())
    kept = []
    for m in masks:
        for k in kept:
            if m | k == k:
                break
        else:
            kept.append(m)
    masks = kept
    # relabel elements rarest-first so the branch element is the lsb
    freq = [0] * U
    for m in masks:
        mm = m
        while mm:
            b = mm & -mm
            freq[b.bit_length() - 1] += 1
            mm ^= b
    order = sorted(range(U), key=freq.__getitem__)
    new = [0] * U
    for i, e in enumerate(order):
        new[e] = i
    nmasks = []
    elems = []
    for m in masks:
        nm = 0
        el = []
        mm = m
        while mm:
            b = mm & -mm
            ee = new[b.bit_length() - 1]
            nm |= 1 << ee
            el.append(ee)
            mm ^= b
        nmasks.append(nm)
        elems.append(el)
    masks = nmasks
    M = len(masks)
    es = [[] for _ in range(U)]
    for i, el in enumerate(elems):
        for e in el:
            es[e].append(i)
    maxsize = max(len(el) for el in elems)
    # water-filled packing weights: raise all element weights uniformly,
    # freezing elements of each set as it becomes tight
    cnt = [len(el) for el in elems]
    slack = [1.0] * M
    active = [True] * U
    w = [0.0] * U
    level = 0.0
    left = U
    while left:
        ratios = [s / c if c else 9.0 for s, c in zip(slack, cnt)]
        dt = min(ratios)
        tight = ratios.index(dt)
        level += dt
        slack = [s - dt * c for s, c in zip(slack, cnt)]
        for e in elems[tight]:
            if active[e]:
                active[e] = False
                w[e] = level
                left -= 1
                for i in es[e]:
                    cnt[i] -= 1
    # refine weights toward the fractional packing optimum by coordinate
    # Newton steps on a quadratic penalty for tight-set violations;
    # the violation sizes double as an approximate primal solution x
    ss = [sum(w[e] for e in el) for el in elems]
    freq = [len(x) for x in es]
    for rho, sweeps in ((5.0, 5), (20.0, 5)):
        inv = 1.0 / rho
        for _ in range(sweeps):
            for e in range(U):
                viol = 0.0
                nv = 0
                minslack = 9.0
                for i in es[e]:
                    d = ss[i] - 1.0
                    if d > 0:
                        viol += d
                        nv += 1
                    elif -d < minslack:
                        minslack = -d
                if nv:
                    delta = (inv - viol) / nv
                else:
                    delta = minslack + inv / freq[e]
                nw = w[e] + delta
                if nw < 0:
                    nw = 0.0
                delta = nw - w[e]
                w[e] = nw
                if delta:
                    for i in es[e]:
                        ss[i] += delta
    worst = max(ss)
    if worst > 1.0:
        w = [x / worst for x in w]
    W = [int(x * 1024) for x in w]
    wroot = sum(W)
    lb = (U + maxsize - 1) // maxsize
    wl = (wroot + 1023) // 1024
    if wl > lb:
        lb = wl
    # candidate sets per element, ordered by approximate primal value
    xs = [s - 1.0 if s > 1.0 else 0.0 for s in ss]
    elem_sets = [[] for _ in range(U)]
    for i in sorted(range(M), key=xs.__getitem__, reverse=True):
        m = masks[i]
        for e in elems[i]:
            elem_sets[e].append(m)
    # greedy covers (primal-value weighted, then plain gain) bound above
    xs10 = [x * 10 for x in xs]
    g = U + 1
    for wgt in (xs10, None):
        unc = full
        gg = 0
        while unc and gg < g:
            best = 0
            bs = -1.0
            for i, m in enumerate(masks):
                gm = m & unc
                if gm:
                    sc = gm.bit_count() + (wgt[i] if wgt else 0)
                    if sc > bs:
                        bs = sc
                        best = m
            unc &= ~best
            gg += 1
        if gg < g:
            g = gg
        if g == lb:
            break
    if g == lb:
        return g
    # byte tables for weight of a gain mask
    tables = []
    for c in range(5):
        t = [0]
        for j in range(8):
            e = c * 8 + j
            wj = W[e] if e < U else 0
            t = t + [x + wj for x in t]
        tables.append(t)
    T0, T1, T2, T3, T4 = tables
    fail = {}

    def dfs(unc, r, bits, wsum, elem_sets=elem_sets, fail=fail,
            maxsize=maxsize, T0=T0, T1=T1, T2=T2, T3=T3, T4=T4):
        if not unc:
            return True
        if r == 0 or bits > r * maxsize or wsum > r * 1024:
            return False
        if fail.get(unc, -1) >= r:
            return False
        e = (unc & -unc).bit_length() - 1
        kept = []
        for s in elem_sets[e]:
            gm = s & unc
            for km in kept:
                if gm | km == km:
                    break
            else:
                if gm == unc:
                    return True
                kept.append(gm)
                gw = (T0[gm & 255] + T1[gm >> 8 & 255] + T2[gm >> 16 & 255]
                      + T3[gm >> 24 & 255] + T4[gm >> 32])
                if dfs(unc & ~gm, r - 1, bits - gm.bit_count(), wsum - gw):
                    return True
        if r > fail.get(unc, -1):
            fail[unc] = r
        return False

    for k in range(g - 1, lb - 1, -1):
        if not dfs(full, k, U, wroot):
            return k + 1
    return lb

def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    for name in sorted(os.listdir(indir)):
        if not name.endswith(".in"):
            continue
        fd = os.open(os.path.join(indir, name), os.O_RDONLY)
        data = os.read(fd, 1 << 26)
        os.close(fd)
        nums = list(map(int, data.split()))
        out = []
        i = 1
        for _ in range(nums[0]):
            U = nums[i]
            M = nums[i + 1]
            i += 2
            masks = []
            for _ in range(M):
                k = nums[i]
                i += 1
                m = 0
                for _ in range(k):
                    m |= 1 << nums[i]
                    i += 1
                masks.append(m)
            out.append(str(solve(U, masks)))
        fd = os.open(os.path.join(outdir, name[:-3] + ".out"),
                     os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o644)
        os.write(fd, ("\n".join(out) + "\n").encode())
        os.close(fd)
    os._exit(0)

if __name__ == "__main__":
    main()
