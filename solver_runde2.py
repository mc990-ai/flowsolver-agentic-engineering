import math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree

_N = 0.3251
_TAUS = 2.02e4
_D1 = 5.82e11
_D2 = 263.15
_A1 = 26.137
_A2 = 51.6
_TM = 543.15
_TW = 318.15
_ALPHA = 7.7e-8
_RHOCP = 940.5 * 3350.0
_HC = 5000.0
_ETA0 = _D1 * math.exp(-_A1 * (_TM - _D2) / (_A2 + _TM - _D2))


def _eta(g):
    g = np.maximum(g, 1e-3)
    return _ETA0 / (1.0 + (_ETA0 * g / _TAUS) ** (1.0 - _N))


def _eta_T(g, T):
    g = np.maximum(g, 1e-3)
    T = np.clip(T, 410.0, 600.0)
    e0 = _D1 * np.exp(-_A1 * (T - _D2) / (_A2 + T - _D2))
    return e0 / (1.0 + (e0 * g / _TAUS) ** (1.0 - _N))


def _dicke_knoten(P, T4):
    n = len(P)
    combos = ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0))
    F = np.concatenate([T4[:, [c[0], c[1], c[2]]] for c in combos])
    O = np.concatenate([T4[:, c[3]] for c in combos])
    Fs = np.sort(F, axis=1)
    order = np.lexsort((Fs[:, 2], Fs[:, 1], Fs[:, 0]))
    Fo = Fs[order]
    diff = np.any(Fo[1:] != Fo[:-1], axis=1)
    first = np.concatenate(([True], diff))
    last = np.concatenate((diff, [True]))
    sel = order[first & last]
    if len(sel) == 0:
        return None
    bF = F[sel]
    bO = O[sel]
    pa, pb, pc = P[bF[:, 0]], P[bF[:, 1]], P[bF[:, 2]]
    nf = np.cross(pb - pa, pc - pa)
    sg = np.sign(np.einsum('ij,ij->i', nf, P[bO] - pa))
    sg[sg == 0] = 1.0
    nf = nf * sg[:, None]  # nach innen
    nrm = np.zeros((n, 3))
    for k in range(3):
        for dd in range(3):
            nrm[:, dd] += np.bincount(bF[:, k], weights=nf[:, dd], minlength=n)
    bn = np.unique(bF)
    samples = np.vstack([P[bn], (pa + pb + pc) / 3.0, 0.5 * (pa + pb),
                         0.5 * (pb + pc), 0.5 * (pa + pc)])
    tree = cKDTree(samples)
    d_all = tree.query(P)[0]
    nb = nrm[bn].copy()
    nl = np.linalg.norm(nb, axis=1)
    okn = nl > 0
    nb[okn] /= nl[okn, None]
    diag = float(np.linalg.norm(P.max(0) - P.min(0)))
    xb = P[bn]
    lo = np.zeros(len(bn))
    hi = np.full(len(bn), diag)
    for _ in range(26):
        mid = 0.5 * (lo + hi)
        dist = tree.query(xb + mid[:, None] * nb)[0]
        gut = dist >= 0.98 * mid
        lo = np.where(gut, mid, lo)
        hi = np.where(gut, hi, mid)
    hb = 2.0 * lo
    hb[~okn] = 0.0
    tb = cKDTree(xb)
    _, ib = tb.query(P)
    hn = np.maximum(2.0 * d_all, hb[ib])
    return hn


def _pcg(K, b, x, mask, dinv, rtol, maxit):
    r = b - (K @ x) * mask
    bn2 = float(b @ b)
    tol2 = (rtol ** 2) * bn2
    z = dinv * r
    d = z.copy()
    rz = float(r @ z)
    it = 0
    while it < maxit and float(r @ r) > tol2 and rz > 0:
        Ad = (K @ d) * mask
        dAd = float(d @ Ad)
        if dAd <= 0:
            break
        al = rz / dAd
        x += al * d
        r -= al * Ad
        z = dinv * r
        rz2 = float(r @ z)
        d = z + (rz2 / rz) * d
        rz = rz2
        it += 1
    return x, it


def solver(punkte, tetras, anspritz, t_vorgabe, umschalt_anteil):
    P = np.asarray(punkte, dtype=float) * 1e-3
    T4 = np.asarray(tetras, dtype=np.int64)
    n = len(P)
    M = len(T4)
    t_v = float(t_vorgabe)
    try:
        u = float(umschalt_anteil)
    except Exception:
        u = 0.9977
    if not np.isfinite(u) or u < 0.95 or u > 1.0:
        u = 0.9977
    start = int(np.argmin(np.linalg.norm(P - np.asarray(anspritz, float) * 1e-3, axis=1)))

    # ---------- Geometrie ----------
    x0 = P[T4[:, 0]]
    ea = P[T4[:, 1]] - x0
    eb = P[T4[:, 2]] - x0
    ec = P[T4[:, 3]] - x0
    bc = np.cross(eb, ec)
    ca = np.cross(ec, ea)
    ab = np.cross(ea, eb)
    det = np.einsum('ij,ij->i', ea, bc)
    vol = np.abs(det) / 6.0
    tiny = 1e-12 * max(float(np.abs(det).max()) if M else 1.0, 1e-300)
    gut = np.abs(det) > tiny
    idet = np.zeros(M)
    idet[gut] = 1.0 / det[gut]
    g1 = bc * idet[:, None]
    g2 = ca * idet[:, None]
    g3 = ab * idet[:, None]
    G = np.stack([-(g1 + g2 + g3), g1, g2, g3], axis=1)
    Lflat = (np.einsum('mik,mjk->mij', G, G) * vol[:, None, None]).reshape(M, 16)

    vol_node = np.bincount(T4.ravel(), weights=np.repeat(vol / 4.0, 4), minlength=n)
    Vtot = float(vol_node.sum())
    if Vtot <= 0 or n == 0:
        return np.zeros(n)
    Q = Vtot / t_v

    # ---------- Matrixmuster ----------
    rows = np.repeat(T4, 4, axis=1).ravel()
    cols = np.tile(T4, (1, 4)).ravel()
    key = rows * n + cols
    uk, inv = np.unique(key, return_inverse=True)
    inv = np.asarray(inv).ravel()
    nnz = len(uk)
    r_of = uk // n
    c_of = uk % n
    indptr = np.zeros(n + 1, dtype=np.int64)
    indptr[1:] = np.cumsum(np.bincount(r_of, minlength=n))
    if nnz < 2 ** 31 - 1:
        indices = c_of.astype(np.int32)
        indptr = indptr.astype(np.int32)
    else:
        indices = c_of
    isdiag = r_of == c_of
    offmask = ~isdiag

    def assemble(kel):
        data = np.bincount(inv, weights=(Lflat * kel[:, None]).ravel(), minlength=nnz)
        K = csr_matrix((data, indices, indptr), shape=(n, n))
        cdata = np.where(offmask, np.maximum(-data, 0.0), 0.0)
        C = csr_matrix((cdata, indices, indptr), shape=(n, n))
        dg = np.zeros(n)
        dg[r_of[isdiag]] = data[isdiag]
        return K, C, dg, cdata

    # ---------- Wanddicke ----------
    hn = None
    try:
        hn = _dicke_knoten(P, T4)
    except Exception:
        hn = None
    if hn is None or not np.all(np.isfinite(hn)):
        el = np.cbrt(np.maximum(vol, 1e-30))
        h_e = np.full(M, 4.0 * float(np.median(el)))
    else:
        hs = np.sort(hn[T4], axis=1)
        h_e = 0.5 * (hs[:, 2] + hs[:, 3])
    pos = h_e[h_e > 0]
    med = float(np.median(pos)) if len(pos) else 1e-3
    h_e = np.clip(h_e, 0.15 * med, max(float(np.percentile(h_e, 99.5)), 0.15 * med))
    wv = np.bincount(T4.ravel(), weights=np.repeat(vol, 4), minlength=n)
    h_node = np.bincount(T4.ravel(), weights=np.repeat(vol * h_e, 4), minlength=n)
    h_node = np.where(wv > 0, h_node / np.maximum(wv, 1e-300), med)
    h_node = np.maximum(h_node, 1e-6)
    wv_safe = np.maximum(wv, 1e-300)

    # ---------- Füllsimulation ----------
    filled = np.zeros(n, dtype=bool)
    f = np.zeros(n)
    t_fill = np.full(n, np.inf)
    filled[start] = True
    f[start] = 1.0
    t_fill[start] = 0.0
    inj_vol = float(vol_node[start])
    t_cur = inj_vol / Q
    carry = 0.0
    p = np.zeros(n)
    eta_e = np.full(M, float(_eta(np.array([500.0]))[0]))
    b = np.zeros(n)
    b[start] = Q

    # Temperatur der Schmelze: Alter der Schmelze je Knoten
    age_n = np.zeros(n)
    T_node = np.full(n, _TM)

    UNITS = 2.0e10
    units = 0.0
    per_iter = float(nnz + 10 * n)
    hist = []
    frac_base = 0.004
    frac = frac_base
    abbruch = False

    while not filled.all():
        etf = t_fill[T4].max(axis=1)
        age = np.where(np.isfinite(etf), np.maximum(t_cur - etf, 0.0), 0.0)
        delta = 0.65 * np.sqrt(_ALPHA * age)
        hf = np.maximum(h_e - 2.0 * delta, 0.1 * h_e)
        kel = hf ** 3 / (12.0 * eta_e * h_e)
        K, C, dg, cdata = assemble(kel)

        mask = filled.astype(float)
        dinv = np.where(filled & (dg > 0), 1.0 / np.where(dg > 0, dg, 1.0), 0.0)
        left = UNITS - units
        maxit = int(min(3000, max(100, 0.5 * left / per_iter)))
        p, its = _pcg(K, b, p * mask, mask, dinv, 1e-5, maxit)

        q = -(K @ p)
        q[filled] = 0.0
        q = np.maximum(q, 0.0)
        qs = float(q.sum())
        if not np.isfinite(qs) or qs <= 0:
            break

        # ---- Alter der Schmelze (stationäre Advektion, warm gestartet) ----
        try:
            flr = filled[r_of] & filled[c_of]
            Fd = np.where(flr, cdata * np.maximum(p[c_of] - p[r_of], 0.0), 0.0)
            Fm = csr_matrix((Fd, indices, indptr), shape=(n, n))
            Fin = np.bincount(r_of, weights=Fd, minlength=n)
            Fin[start] += Q
            den = Fin + vol_node / max(t_cur, 1e-9)
            for _ in range(12):
                age_n = np.where(filled, (vol_node + Fm @ age_n) / den, 0.0)
            age_n = np.clip(np.nan_to_num(age_n, nan=0.0, posinf=t_cur), 0.0, t_cur)
        except Exception:
            age_n = np.where(filled, np.minimum(age_n, t_cur), 0.0)

        # Zähigkeit für den nächsten Schritt
        gp = np.einsum('mij,mi->mj', G, p[T4])
        gn = np.linalg.norm(gp, axis=1)
        touched = filled[T4].any(axis=1)
        gam = hf * gn / (2.0 * eta_e)

        # Temperatur: Abkühlung an der Wand und Scherwärme
        cond = 4.0 * np.sqrt(_ALPHA * age_n / math.pi)
        htc = 2.0 * _HC * age_n / _RHOCP
        dfc = np.minimum(cond, htc) / h_node
        cool = (_TM - _TW) * np.minimum(0.5 * dfc, 0.4)
        rate_e = (hf * gn) ** 2 / (12.0 * eta_e * _RHOCP)
        rate_e = np.where(touched & np.isfinite(rate_e), rate_e, 0.0)
        rate_n = np.bincount(T4.ravel(), weights=np.repeat(vol * rate_e, 4),
                             minlength=n) / wv_safe
        heat = np.minimum(rate_n * age_n, 25.0)
        T_node = np.where(filled, _TM - cool + heat, _TM)
        T_e = T_node[T4].mean(axis=1)

        en = _eta_T(gam, T_e)
        en = np.where(np.isfinite(en) & (en > 0), en, eta_e)
        eta_e = np.where(touched, np.exp(0.5 * (np.log(eta_e) + np.log(en))), eta_e)

        # Schrittweite
        rem = vol_node * (1.0 - f)
        rem[filled] = 0.0
        rem = np.maximum(rem, 0.0)
        share = q / qs
        fr = share > 0
        need = float(np.min(rem[fr] / share[fr])) * 1.000001
        dV = min(frac * Vtot, max(0.12 * inj_vol, 2e-4 * Vtot))
        dV = max(dV, need)
        dV = min(dV, max(Vtot - inj_vol, need))
        dV = max(dV, 1e-30)
        dt = dV / Q
        tot = dV + carry
        carry = 0.0
        recv = share * tot
        rho = recv / dt

        act = (~filled) & (recv > 0) & (recv >= rem * (1 - 1e-9))
        rounds = 0
        while act.any() and rounds < 2000:
            idx = np.nonzero(act)[0]
            o = np.maximum(recv[idx] - rem[idx], 0.0)
            rr = rho[idx]
            tau = np.clip(dt - o / np.maximum(rr, 1e-300), 0.0, dt)
            t_fill[idx] = t_cur + tau
            filled[idx] = True
            f[idx] = 1.0
            recv[idx] = 0.0
            rho[idx] = 0.0
            U = (~filled).astype(float)
            srow = C @ U
            sr = srow[idx]
            okk = sr > 0
            carry += float(o[~okk].sum())
            ov = np.zeros(n)
            rv = np.zeros(n)
            ov[idx[okk]] = o[okk] / sr[okk]
            rv[idx[okk]] = rr[okk] / sr[okk]
            add_o = (C @ ov) * U
            add_r = (C @ rv) * U
            recv += add_o
            rho += add_r
            act = (add_o > 0) & (~filled) & (recv >= rem * (1 - 1e-9))
            rounds += 1
        part = (~filled) & (recv > 0) & (vol_node > 0)
        f[part] = np.minimum(f[part] + recv[part] / vol_node[part], 0.999999)

        t_cur += dt
        inj_vol += dV

        su = its * per_iter + 200.0 * M + rounds * (3.0 * nnz + 10.0 * n) + 5.0 * nnz \
            + 14.0 * (nnz + 4.0 * n)
        units += su
        hist.append(su)
        avg = float(np.mean(hist[-10:]))
        left = UNITS - units
        rv_frac = max(1.0 - inj_vol / Vtot, 0.0)
        if left < 2.0 * avg:
            abbruch = True
            break
        frac_need = rv_frac * avg / left
        frac = min(0.05, max(frac_base, 1.25 * frac_need))

    # ---------- Rest (unerreichbar oder Rechenbudget erschöpft) ----------
    rest = ~np.isfinite(t_fill)
    if rest.any():
        rr_ = r_of[offmask]
        cc_ = c_of[offmask]
        w = np.linalg.norm(P[rr_] - P[cc_], axis=1) + 1e-12
        Gr = csr_matrix((w, (rr_, cc_)), shape=(n, n))
        src = np.nonzero(~rest)[0]
        try:
            dist = dijkstra(Gr, directed=True, indices=src, min_only=True)
        except Exception:
            dist = np.full(n, np.inf)
        dist = np.asarray(dist, dtype=float)
        bad = ~np.isfinite(dist)
        mx = float(dist[~bad].max()) if (~bad).any() else 0.0
        dist[bad] = mx + 1.0 + np.linalg.norm(P[bad] - P[start], axis=1)
        dist = dist - 1e-9 * f
        t_fill[rest] = t_cur + 1e3 + dist[rest]

    # ---------- Umrechnung in Zeiten ----------
    order = np.lexsort((np.arange(n), t_fill))
    cv = vol_node[order]
    s_ord = (np.cumsum(cv) - 0.5 * cv) / Vtot
    s = np.empty(n)
    s[order] = np.clip(s_ord, 0.0, 1.0)

    T0 = t_v * 1.0224
    age = np.clip(T0 - s * T0, 0.0, None)
    dl = 0.73 * np.sqrt(_ALPHA * age)
    fz = np.minimum(1.0, 2.0 * dl / np.maximum(h_node, 1e-6))
    ff = 100.0 * 0.6 * float(np.sum(vol_node * fz)) / Vtot
    S = float(np.interp(math.log(max(ff, 1e-4)),
                        np.log([0.05, 0.25, 0.75, 1.5, 3.0, 6.0, 15.0]),
                        [1.1, 1.65, 2.23, 2.52, 2.84, 3.17, 3.6])) / 100.0

    B_OFF = 0.7

    def tmap(x):
        x = np.clip(x, 0.0, 1.0)
        ramp = np.minimum(1.0, x / 0.01)
        return t_v * (x + S * (B_OFF + (1.0 - B_OFF) * x) * ramp)

    t_u = float(tmap(np.array([u]))[0])
    t_out = np.where(s <= u, tmap(s), t_u + (s - u) * t_v * (1.0 + S) * 1.15)
    t_out[start] = 0.0
    t_out = np.nan_to_num(t_out, nan=t_v, posinf=t_v * 1.05, neginf=0.0)
    return t_out.astype(float)
