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
_KL = 0.244
_K_HTC = _KL / _HC
_ETA0 = _D1 * math.exp(-_A1 * (_TM - _D2) / (_A2 + _TM - _D2))
# Repräsentativer Punkt im Spalt (Ä1 Runde 4): (3n/(2n+1))^(n/(1-n)) = 0.776
_E_SPALT = (3.0 * _N / (2.0 * _N + 1.0)) ** (_N / (1.0 - _N))
# Runde 5, Ä3: zusätzlicher Frontrückstand in konvexen Kanten, in Wanddicken
_K_KANTE = 0.3

# ---------- Runde 6: Haftung an der Wand in dicken, aufgelösten Bereichen ----------
# Schalter für Ä1 und Ä2. Bei False gilt form_e = 1 und w_form_n = 0 (genau Runde 5.1).
_PSI_FORM = True
_F_MIN = 0.15        # empirisch: hält reine Wandelemente füllbar, begrenzt den Kontrast
_F_MAX = 1.3         # strukturviskoses Profil: Maximum/Mittel = (2n+1)/(n+1) = 1.25
_LAGEN_0 = 2.5       # unter so vielen Elementlagen über die Dicke: keine Wirkung
_LAGEN_1 = 5.0       # ab so vielen Lagen: volle Wirkung
_FORM_QUELL = 1.0    # Ä2: Rücknahme der Quellströmungs-Korrektur, wo Ä1 wirkt


def _eta(g):
    g = np.maximum(g, 1e-3)
    return _ETA0 / (1.0 + (_ETA0 * g / _TAUS) ** (1.0 - _N))


def _eta_T(g, T):
    g = np.maximum(g, 1e-3)
    T = np.clip(T, 410.0, 600.0)
    e0 = _D1 * np.exp(-_A1 * (T - _D2) / (_A2 + T - _D2))
    return e0 / (1.0 + (e0 * g / _TAUS) ** (1.0 - _N))


def _rand_maske(T4, n):
    """Knoten auf der Oberfläche (Flächen, die nur zu einem Tetraeder gehören)."""
    combos = ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
    F = np.concatenate([T4[:, [c[0], c[1], c[2]]] for c in combos])
    Fs = np.sort(F, axis=1)
    order = np.lexsort((Fs[:, 2], Fs[:, 1], Fs[:, 0]))
    Fo = Fs[order]
    diff = np.any(Fo[1:] != Fo[:-1], axis=1)
    first = np.concatenate(([True], diff))
    last = np.concatenate((diff, [True]))
    sel = order[first & last]
    m = np.zeros(n, dtype=bool)
    if len(sel):
        m[np.unique(F[sel])] = True
    return m


def _dicke_roh(P, T4):
    """Rohe Kugeldicke je Knoten mit der Radius-Suche von klein nach groß (Ä1).
    Liefert ein Dict mit allen Zwischenwerten oder None (kein Rand gefunden)."""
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
    nlen = np.linalg.norm(nb, axis=1)
    okn = np.isfinite(nlen) & (nlen > 0)
    nb[okn] /= nlen[okn, None]
    nb[~okn] = 0.0
    diag = float(np.linalg.norm(P.max(0) - P.min(0)))
    xb = P[bn]
    m = len(bn)

    # ---- Ä1: Start klein, verdoppeln bis zum ersten Scheitern, dann Bisektion ----
    lo = np.zeros(m)
    hi = np.zeros(m)
    kontakt = np.zeros(m, dtype=bool)   # ein Radius ist gescheitert
    if np.isfinite(diag) and diag > 0:
        r0 = 1e-4 * diag
        r = np.full(m, r0)
        aktiv = okn.copy()
        runde = 0
        while aktiv.any() and runde < 64:
            ia = np.nonzero(aktiv)[0]
            ra = r[ia]
            dist = tree.query(xb[ia] + ra[:, None] * nb[ia])[0]
            ok = dist >= 0.98 * ra
            ip = ia[ok]
            ifl = ia[~ok]
            lo[ip] = ra[ok]
            r[ip] = 2.0 * ra[ok]
            hi[ifl] = ra[~ok]
            kontakt[ifl] = True
            aktiv[ifl] = False
            aktiv[ip[r[ip] > diag]] = False
            runde += 1
        bis = kontakt & (lo > 0)
        ibs = np.nonzero(bis)[0]
        if len(ibs):
            xl = xb[ibs]
            nl = nb[ibs]
            l_ = lo[ibs].copy()
            h_ = hi[ibs].copy()
            for _ in range(20):
                mid = 0.5 * (l_ + h_)
                dist = tree.query(xl + mid[:, None] * nl)[0]
                gut = dist >= 0.98 * mid
                l_ = np.where(gut, mid, l_)
                h_ = np.where(gut, h_, mid)
            lo[ibs] = l_
            hi[ibs] = h_
    else:
        bis = np.zeros(m, dtype=bool)

    # Startradius gescheitert: lo = 0, also hb = 0. Nie gescheitert: hb = 2*lo.
    hb = 2.0 * lo
    hb[~okn] = 0.0
    tb = cKDTree(xb)
    _, ib = tb.query(P)
    hn = np.maximum(2.0 * d_all, hb[ib])
    return {
        'bF': bF, 'pa': pa, 'pb': pb, 'pc': pc, 'nf': nf, 'bn': bn,
        'samples': samples, 'tree': tree, 'd_all': d_all, 'nb': nb, 'okn': okn,
        'xb': xb, 'lo': lo, 'hi': hi, 'bis': bis, 'hb': hb, 'ib': ib, 'hn': hn,
    }


def _dicke_knoten(P, T4):
    """Rohe Kugeldicke je Knoten (mit Ä1, Kanten bleiben klein)."""
    R = _dicke_roh(P, T4)
    if R is None:
        return None
    return R['hn']


def _dicke_felder(P, T4):
    """Liefert (hn_roh, hn_rep, w_kante) oder None.
    hn_roh: rohe Kugeldicke, hn_rep: Kanten-/Eckknoten repariert,
    w_kante: Gewicht konvexer Kanten je Knoten (0 bis 1, Innenknoten 0)."""
    R = _dicke_roh(P, T4)
    if R is None:
        return None
    n = len(P)
    bF = R['bF']
    pa, pb, pc = R['pa'], R['pb'], R['pc']
    nf = R['nf']
    bn = R['bn']
    samples = R['samples']
    tree = R['tree']
    d_all = R['d_all']
    nb = R['nb']
    okn = R['okn']
    xb = R['xb']
    hi = R['hi']
    bis = R['bis']
    hb = R['hb']
    ib = R['ib']
    hn_roh = R['hn']
    m = len(bn)

    # ---- 1. Kontaktwinkel am ersten gescheiterten Radius ----
    cosphi = np.ones(m)
    ik = np.nonzero(bis)[0]
    if len(ik):
        c = xb[ik] + hi[ik][:, None] * nb[ik]
        _, iy = tree.query(c)
        iy = np.clip(np.asarray(iy, dtype=np.int64), 0, len(samples) - 1)
        v = samples[iy] - c
        vl = np.linalg.norm(v, axis=1)
        cp = -np.einsum('ij,ij->i', nb[ik], v) / np.where(vl > 0, vl, 1.0)
        cp = np.where(vl > 0, cp, 1.0)
        cosphi[ik] = np.nan_to_num(cp, nan=1.0, posinf=1.0, neginf=1.0)

    # ---- 2. Kantengewicht (nur konvexe Kanten und Ecken) ----
    nhat = np.zeros((n, 3))
    nhat[bn] = nb
    fl = np.linalg.norm(nf, axis=1)
    fok = np.isfinite(fl) & (fl > 0)
    nfh = nf / np.where(fok, fl, 1.0)[:, None]
    area = np.where(fok, 0.5 * fl, 0.0)
    cen = (pa + pb + pc) / 3.0
    cmin = np.ones(n)
    konv = np.zeros(n)
    for k in range(3):
        nd = bF[:, k]
        nk = nhat[nd]
        dk = np.einsum('ij,ij->i', nfh, nk)
        dk = np.where(fok, dk, 1.0)
        dk = np.nan_to_num(dk, nan=1.0, posinf=1.0, neginf=1.0)
        np.minimum.at(cmin, nd, dk)
        wk_ = area * np.einsum('ij,ij->i', cen - P[nd], nk)
        wk_ = np.nan_to_num(wk_, nan=0.0, posinf=0.0, neginf=0.0)
        konv += np.bincount(nd, weights=wk_, minlength=n)
    w_kante = np.where(konv > 0, np.clip((1.0 - cmin - 0.03) / 0.26, 0.0, 1.0), 0.0)
    w_kante = np.clip(np.nan_to_num(w_kante, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)

    # ---- 3. Gültige Randknoten ----
    gueltig = bis & okn & (cosphi <= -0.5) & (w_kante[bn] <= 0.3) \
        & np.isfinite(hb) & (hb > 0)

    # ---- 4. Reparatur nur der ungültigen Randknoten ----
    hb_rep = hb.copy()
    gv = np.nonzero(gueltig)[0]
    ug = np.nonzero(~gueltig)[0]
    if len(gv) and len(ug):
        tu = cKDTree(xb[ug])
        best = np.zeros(len(ug))
        CH = 4000
        for s0 in range(0, len(gv), CH):
            g = gv[s0:s0 + CH]
            lst = tu.query_ball_point(xb[g], 0.75 * hb[g])
            ln = np.fromiter((len(l) for l in lst), dtype=np.int64, count=len(g))
            if int(ln.sum()) == 0:
                continue
            flat = np.concatenate([np.asarray(l, dtype=np.int64) for l in lst if len(l)])
            np.maximum.at(best, flat, np.repeat(hb[g], ln))
        ohne = ~(best > 0)
        if ohne.any():
            tv = cKDTree(xb[gv])
            _, jn = tv.query(xb[ug[ohne]])
            jn = np.clip(np.asarray(jn, dtype=np.int64), 0, len(gv) - 1)
            best[ohne] = hb[gv[jn]]
        best = np.nan_to_num(best, nan=0.0, posinf=0.0, neginf=0.0)
        hb_rep[ug] = np.maximum(hb[ug], best)
    hb_rep = np.where(np.isfinite(hb_rep), hb_rep, hb)
    hb_rep = np.maximum(hb_rep, hb)   # kein Wert sinkt unter seinen Rohwert

    # ---- 5. Knotenfeld ----
    hn_rep = np.maximum(2.0 * d_all, hb_rep[ib])
    return hn_roh, hn_rep, w_kante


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


def _form_faktor(T4, vol, psi_e, cb, h_e, w_e, glatt, n):
    """Runde 6, Ä1: Formfaktor auf die Leitfähigkeit.
    psi_e: psi je Element (mit Netzkorrektur), cb: Dickenmittel von 12*psi/h^2 je
    Knoten (ungeclippt), h_e: Wanddicke je Element, w_e: Gewicht (h_e/med)^2,
    glatt: (A2, Wn, m2, di2) des vorhandenen Glättungsoperators.
    Liefert (form_e [M], w_form_n [n], Anzahl PCG-Iterationen)."""
    M = len(T4)
    A2, Wn, m2, di2 = glatt
    T4flat = T4.ravel()
    its = 0

    vol_ = np.maximum(np.nan_to_num(np.asarray(vol, dtype=float),
                                    nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    h_ = np.maximum(np.nan_to_num(np.asarray(h_e, dtype=float),
                                  nan=0.0, posinf=0.0, neginf=0.0), 1e-12)
    gew = vol_ * np.maximum(np.nan_to_num(np.asarray(w_e, dtype=float),
                                          nan=0.0, posinf=0.0, neginf=0.0), 0.0) / 4.0

    # ---- Schritt 4 (Rohwert): Auflösung, Elementlagen über die Dicke ----
    # a_e = Kantenlänge des gleich großen regulären Tetraeders (V = a^3 / 8.485)
    a_e = np.cbrt(8.485 * vol_)
    a_ok = a_e > 0
    N_e = np.where(a_ok, h_ / np.where(a_ok, a_e, 1.0), 0.0)
    N_e = np.nan_to_num(N_e, nan=0.0, posinf=0.0, neginf=0.0)
    w_roh = np.clip((N_e - _LAGEN_0) / (_LAGEN_1 - _LAGEN_0), 0.0, 1.0)
    w_roh = np.nan_to_num(w_roh, nan=0.0, posinf=0.0, neginf=0.0)
    if not np.any((w_roh > 0) & (gew > 0)):
        # Kein aufgelöster Bereich: Gewicht ist überall 0, also form_e = 1.
        return np.ones(M), np.zeros(n), 0

    # ---- Schritt 1: Rohform = psi geteilt durch sein Dickenmittel ----
    c_e = np.nan_to_num(np.asarray(cb, dtype=float)[T4].mean(axis=1),
                        nan=1.0, posinf=1.0, neginf=1.0)
    ps = np.maximum(np.nan_to_num(np.asarray(psi_e, dtype=float),
                                  nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    form = 12.0 * ps / (np.maximum(c_e, 0.05) * h_ ** 2)
    form = np.nan_to_num(form, nan=1.0, posinf=_F_MAX, neginf=_F_MIN)

    # ---- Schritt 2: begrenzen ----
    form = np.clip(form, _F_MIN, _F_MAX)

    # ---- Schritt 3: normieren (Summe von kel über die Dicke bleibt erhalten) ----
    rhs = np.bincount(T4flat, weights=np.repeat(gew * form, 4), minlength=n)
    g, it1 = _pcg(A2, rhs * m2, m2.copy(), m2, di2, 1e-6, 1500)
    its += int(it1)
    g = np.nan_to_num(g, nan=1.0, posinf=1.0, neginf=1.0)
    g_e = np.nan_to_num(g[T4].mean(axis=1), nan=1.0, posinf=2.0, neginf=0.5)
    form = form / np.clip(g_e, 0.5, 2.0)
    form = np.clip(np.nan_to_num(form, nan=1.0, posinf=1.6, neginf=_F_MIN), _F_MIN, 1.6)

    # ---- Schritt 4: Auflösungsgewicht glätten ----
    # Startwert 0: bei rechter Seite 0 bleibt das Gewicht exakt 0.
    rhs_w = np.bincount(T4flat, weights=np.repeat(gew * w_roh, 4), minlength=n)
    wn, it2 = _pcg(A2, rhs_w * m2, np.zeros(n), m2, di2, 1e-6, 1500)
    its += int(it2)
    w_form_n = np.clip(np.nan_to_num(wn, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)
    w_form_e = np.clip(np.nan_to_num(w_form_n[T4].mean(axis=1),
                                     nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)

    # ---- Schritt 5: Ergebnis ----
    form_e = 1.0 + w_form_e * (form - 1.0)
    form_e = np.where(np.isfinite(form_e), form_e, 1.0)
    form_e = np.clip(form_e, _F_MIN, 1.6)
    return form_e, w_form_n, its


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

    # ---------- Wanddicke (Runde 5: Ä1 + Ä2) ----------
    hn_roh = None
    hn_rep = None
    w_kante = np.zeros(n)
    felder_ok = False
    try:
        res = None  # Runde 5.1: Ä2 und Ä3 abgeschaltet, Rückfall mit Ä1
        if res is not None:
            hr = np.asarray(res[0], dtype=float)
            hp = np.asarray(res[1], dtype=float)
            wk = np.asarray(res[2], dtype=float)
            if hr.shape == (n,) and hp.shape == (n,) and wk.shape == (n,) \
                    and np.all(np.isfinite(hr)) and np.all(np.isfinite(hp)):
                hn_roh = hr
                hn_rep = hp
                w_kante = np.clip(np.nan_to_num(wk, nan=0.0, posinf=0.0, neginf=0.0),
                                  0.0, 1.0)
                felder_ok = True
    except Exception:
        felder_ok = False
    if not felder_ok:
        # Rückfall laut Plan: alte Regel auf der rohen Dicke, kein Kantengewicht
        w_kante = np.zeros(n)
        hn_rep = None
        try:
            hn_roh = _dicke_knoten(P, T4)
            if hn_roh is not None:
                hn_roh = np.asarray(hn_roh, dtype=float)
                if hn_roh.shape != (n,):
                    hn_roh = None
        except Exception:
            hn_roh = None
    if felder_ok:
        hs = np.sort(hn_rep[T4], axis=1)
        h_e = 0.5 * (hs[:, 1] + hs[:, 2])      # Median der vier Knoten
    elif hn_roh is not None and np.all(np.isfinite(hn_roh)):
        hs = np.sort(hn_roh[T4], axis=1)
        h_e = 0.5 * (hs[:, 2] + hs[:, 3])      # alte Regel: zwei größte Werte
    else:
        el = np.cbrt(np.maximum(vol, 1e-30))
        h_e = np.full(M, 4.0 * float(np.median(el)))
    pos = h_e[h_e > 0]
    med = float(np.median(pos)) if len(pos) else 1e-3
    h_e = np.clip(h_e, 0.15 * med, max(float(np.percentile(h_e, 99.5)), 0.15 * med))
    wv = np.bincount(T4.ravel(), weights=np.repeat(vol, 4), minlength=n)
    h_node = np.bincount(T4.ravel(), weights=np.repeat(vol * h_e, 4), minlength=n)
    h_node = np.where(wv > 0, h_node / np.maximum(wv, 1e-300), med)
    h_node = np.maximum(h_node, 1e-6)
    wv_safe = np.maximum(wv, 1e-300)

    # ---------- Haftung an allen Wänden: Poisson-Profil ----------
    # Laplace(psi) = -1, psi = 0 an der Wand. Im Spalt ist der Mittelwert h^2/12,
    # im Kanal ergibt das Integral genau den Kanalwiderstand (Seitenwände bremsen).
    # corr = über die Dicke gemitteltes 12*psi/h^2 (gewichtet, erhält das Integral).
    corr = np.ones(M)
    psi_n = None
    cbar_n = None
    glatt = None
    # Runde 6: Größen für den Formfaktor (werden nur bei Erfolg gesetzt)
    psi_e_form = None
    cb_form = None
    w_e_form = None
    its_extra = 0
    try:
        rand = _rand_maske(T4, n)
        if rand.any() and (~rand).any():
            K1, _, dg1, _ = assemble(np.ones(M))
            frei = (~rand) & (dg1 > 0)
            mk = frei.astype(float)
            di1 = np.where(frei, 1.0 / np.where(dg1 > 0, dg1, 1.0), 0.0)
            psi, it1 = _pcg(K1, vol_node * mk, np.zeros(n), mk, di1, 1e-6, 1500)
            its_extra += it1
            psi = np.maximum(np.nan_to_num(psi, nan=0.0, posinf=0.0, neginf=0.0), 0.0) * mk
            psi_e = psi[T4].mean(axis=1)

            # ---- Netzkorrektur nur quer zur Wand ----
            # Mittlerer Interpolationsfehler linearer Elemente: Summe (e·n)^2 / 40,
            # n = Richtung des Gradienten von psi (Richtung der Krümmung).
            try:
                gps = np.einsum('mij,mi->mj', G, psi[T4])
                gl = np.linalg.norm(gps, axis=1)
                gl = np.nan_to_num(gl, nan=0.0, posinf=0.0, neginf=0.0)
                posg = gl[gl > 0]
                if len(posg):
                    thr = 0.05 * float(np.median(posg))
                    okg = (gl > 0) & (gl >= thr)
                    nv = gps / np.where(okg, gl, 1.0)[:, None]
                    kk = np.zeros(M)
                    for ed in (ea, eb, ec, eb - ea, ec - ea, ec - eb):
                        kk += np.einsum('ij,ij->i', ed, nv) ** 2
                    kk = np.where(okg, kk / 40.0, 0.0)
                    kk = np.nan_to_num(kk, nan=0.0, posinf=0.0, neginf=0.0)
                    kk = np.maximum(kk, 0.0)
                    psi_e = psi_e + kk
            except Exception:
                pass

            w_e = (h_e / med) ** 2
            src_e = 12.0 * psi_e / (med ** 2)
            Wn = np.bincount(T4.ravel(), weights=np.repeat(vol * w_e / 4.0, 4), minlength=n)
            b2 = np.bincount(T4.ravel(), weights=np.repeat(vol * src_e / 4.0, 4), minlength=n)
            kl = (0.75 * h_e) ** 2 * w_e
            data2 = np.bincount(inv, weights=(Lflat * kl[:, None]).ravel(), minlength=nnz)
            dg2 = np.zeros(n)
            dg2[r_of[isdiag]] = data2[isdiag]
            data2[isdiag] += Wn[r_of[isdiag]]
            A2 = csr_matrix((data2, indices, indptr), shape=(n, n))
            dA = dg2 + Wn
            ok2 = dA > 0
            m2 = ok2.astype(float)
            di2 = np.where(ok2, 1.0 / np.where(ok2, dA, 1.0), 0.0)
            cb, it2 = _pcg(A2, b2 * m2, m2.copy(), m2, di2, 1e-6, 1500)
            its_extra += it2
            cb = np.nan_to_num(cb, nan=1.0, posinf=1.0, neginf=1.0)
            c_e = cb[T4].mean(axis=1)
            mean_c = float(np.sum(vol * c_e) / max(float(vol.sum()), 1e-300))
            if np.isfinite(mean_c) and 0.15 <= mean_c <= 1.3:
                corr = np.clip(c_e, 0.2, 1.25)
                psi_n = psi
                cbar_n = np.clip(cb, 0.2, 1.25)
                glatt = (A2, Wn, m2, di2)
                # Runde 6: für den Formfaktor merken (psi_e mit Netzkorrektur,
                # cb ungeclippt, w_e)
                psi_e_form = psi_e
                cb_form = cb
                w_e_form = w_e
    except Exception:
        corr = np.ones(M)
        psi_n = None
        cbar_n = None
        glatt = None
        psi_e_form = None
        cb_form = None
        w_e_form = None

    # ---------- Runde 6, Ä1: Formfaktor auf die Leitfähigkeit ----------
    # form_e = 1 und w_form_n = 0 ergeben genau Runde 5.1.
    form_e = np.ones(M)
    w_form_n = np.zeros(n)
    if _PSI_FORM:
        try:
            if psi_n is not None and glatt is not None and psi_e_form is not None \
                    and cb_form is not None and w_e_form is not None:
                fe, wfn, itf = _form_faktor(T4, vol, psi_e_form, cb_form, h_e,
                                            w_e_form, glatt, n)
                fe = np.asarray(fe, dtype=float)
                wfn = np.asarray(wfn, dtype=float)
                try:
                    its_extra += int(itf)
                except Exception:
                    pass
                if fe.shape == (M,) and wfn.shape == (n,):
                    fe = np.where(np.isfinite(fe) & (fe > 0), fe, 1.0)
                    form_e = np.clip(fe, _F_MIN, 1.6)
                    w_form_n = np.clip(np.nan_to_num(wfn, nan=0.0, posinf=0.0,
                                                     neginf=0.0), 0.0, 1.0)
        except Exception:
            form_e = np.ones(M)
            w_form_n = np.zeros(n)

    # ---------- Faktor für die Scherrate (repräsentativer Punkt, Seitenwände) ----------
    # f_tau = Lastanteil der Hauptwände, e = repräsentativer Punkt (Spalt 0.776, Quadrat 0.82).
    # Fällt der Poisson-Block aus (corr = 1), ergibt sich sfak = e_spalt.
    try:
        c1 = np.clip(np.nan_to_num(corr, nan=1.0, posinf=1.0, neginf=0.2), 0.2, 1.0)
        f_tau = 0.63 / (1.63 - c1)
        e_rep = _E_SPALT + 0.09 * (1.0 - f_tau)
        sfak = e_rep * f_tau
        sfak = np.nan_to_num(sfak, nan=_E_SPALT, posinf=_E_SPALT, neginf=_E_SPALT)
        sfak = np.clip(sfak, 0.2, 1.0)
    except Exception:
        sfak = np.full(M, _E_SPALT)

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

    # Elemente, deren Zähigkeit schon einmal aktualisiert wurde
    beruehrt = np.zeros(M, dtype=bool)
    T4flat = T4.ravel()

    UNITS = 2.0e10
    per_iter = float(nnz + 10 * n)
    units = float(its_extra) * per_iter
    hist = []
    frac_base = 0.004
    frac = frac_base
    abbruch = False

    while not filled.all():
        touched = filled[T4].any(axis=1)

        # ---- neu benetzte Elemente übernehmen die Zähigkeit der gefüllten Nachbarn ----
        try:
            neu = touched & (~beruehrt)
            if neu.any() and beruehrt.any():
                wb = np.where(beruehrt, vol, 0.0)
                le = np.log(np.maximum(eta_e, 1e-300))
                den_b = np.bincount(T4flat, weights=np.repeat(wb, 4), minlength=n)
                num_b = np.bincount(T4flat, weights=np.repeat(wb * le, 4), minlength=n)
                gueltig = filled & (den_b > 0)
                ln_n = np.where(gueltig, num_b / np.maximum(den_b, 1e-300), 0.0)
                idn = np.nonzero(neu)[0]
                tn = T4[idn]
                gm = gueltig[tn]
                cnt = gm.sum(axis=1)
                sm = (ln_n[tn] * gm).sum(axis=1)
                okc = cnt > 0
                if okc.any():
                    val = np.exp(sm[okc] / cnt[okc])
                    ziel = idn[okc]
                    fin = np.isfinite(val) & (val > 0)
                    eta_e[ziel[fin]] = val[fin]
        except Exception:
            pass

        etf = t_fill[T4].max(axis=1)
        age = np.where(np.isfinite(etf), np.maximum(t_cur - etf, 0.0), 0.0)

        # ---- Randschicht, stehend oder bei Durchfluss (Lévêque) ----
        delta_steh = 0.65 * np.sqrt(_ALPHA * age)
        a_e = np.maximum(np.nan_to_num(age_n[T4].mean(axis=1), nan=0.0, posinf=t_cur,
                                       neginf=0.0), 0.0)
        delta_fluss = np.maximum(0.61 * np.cbrt(_ALPHA * a_e * h_e) - _K_HTC, 0.0)
        delta_fluss = np.nan_to_num(delta_fluss, nan=np.inf, posinf=np.inf, neginf=0.0)
        delta = np.minimum(delta_steh, delta_fluss)
        hf = np.maximum(h_e - 2.0 * delta, 0.1 * h_e)
        # Runde 6, Ä1: Formfaktor (form_e = 1 ergibt Runde 5.1)
        kel = hf ** 3 / (12.0 * eta_e * h_e) * corr * form_e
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
        # Scherrate am repräsentativen Punkt, Seitenwände tragen mit
        gam = sfak * hf * gn / (2.0 * eta_e)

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
        beruehrt |= touched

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
    done = ~rest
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

    # ---------- Quellströmung: Wand später, Kern früher ----------
    # Die Simulation liefert die mittlere Front über die Dicke. Bei haftender Wand
    # ist die Front etwa ein Halbkreis: Rückstand (h/2)*(1 - sqrt(rho*(2-rho))),
    # Mittelwert (h/2)*(1 - pi/4). rho*(2-rho) folgt aus psi / (1.5 * Dickenmittel).
    t_adj = t_fill.copy()
    try:
        if psi_n is not None and glatt is not None and int(done.sum()) > 4:
            A2, Wn, m2, di2 = glatt
            T_done = float(t_fill[done].max())
            if T_done > 0:
                tt = np.where(done, t_fill, T_done)
                tb_, _ = _pcg(A2, Wn * tt * m2, tt * m2, m2, di2, 1e-6, 1000)
                gt = np.einsum('mij,mi->mj', G, tb_[T4])
                s_e = np.linalg.norm(gt, axis=1)
                ok_e = gut & done[T4].all(axis=1) & np.isfinite(s_e)
                we = np.where(ok_e, vol, 0.0)
                s_e = np.where(ok_e, s_e, 0.0)
                den_s = np.bincount(T4.ravel(), weights=np.repeat(we, 4), minlength=n)
                num_s = np.bincount(T4.ravel(), weights=np.repeat(we * s_e, 4), minlength=n)
                s_n = np.where(den_s > 0, num_s / np.maximum(den_s, 1e-300), 0.0)
                pv = s_n[s_n > 0]
                if len(pv):
                    s_n = np.minimum(s_n, 3.0 * float(np.median(pv)))
                    h2n = np.bincount(T4.ravel(), weights=np.repeat(vol * h_e ** 2, 4),
                                      minlength=n) / wv_safe
                    Fb = np.maximum(cbar_n * h2n, 1e-30)
                    ratio = np.clip(8.0 * psi_n / Fb, 0.0, 1.0)
                    gq = 0.5 * (1.0 - np.sqrt(ratio)) - 0.5 * (1.0 - math.pi / 4.0)
                    dts = gq * np.sqrt(Fb) * s_n
                    dts = np.nan_to_num(dts, nan=0.0, posinf=0.0, neginf=0.0)
                    # ---- Runde 6, Ä2: Korrektur zurücknehmen, wo Ä1 wirkt ----
                    # Mit Ä1 erzeugt die Simulation den Wandrückstand selbst.
                    if _PSI_FORM:
                        try:
                            fq = 1.0 - _FORM_QUELL * w_form_n
                            fq = np.clip(np.nan_to_num(fq, nan=1.0, posinf=1.0,
                                                       neginf=0.0), 0.0, 1.0)
                            if fq.shape == dts.shape:
                                dts = dts * fq
                        except Exception:
                            pass
                    # ---- Runde 5, Ä3: zusätzlicher Rückstand an konvexen Kanten/Ecken ----
                    try:
                        zus = _K_KANTE * w_kante * h_node * s_n
                        zus = np.nan_to_num(zus, nan=0.0, posinf=0.0, neginf=0.0)
                        dts = dts + np.maximum(zus, 0.0)
                    except Exception:
                        pass
                    dts = np.clip(dts, -0.1 * T_done, 0.1 * T_done)
                    t_adj = np.where(done, t_fill + dts, t_fill)
    except Exception:
        t_adj = t_fill.copy()

    # ---------- Eingespritzter Volumenanteil je Knoten ----------
    # x = Anteil des Volumens, der eingespritzt ist, wenn der Knoten voll wird
    # (Uhr der Simulation, fester Volumenstrom). Das Volumen in den halb gefüllten
    # Frontknoten ist darin enthalten.
    x = np.zeros(n)
    if rest.any():
        x_c = float(np.clip(t_cur / t_v, 0.0, 1.0))
        if done.any():
            x[done] = np.clip(t_adj[done] / t_v, 0.0, x_c)
        idx = np.nonzero(rest)[0]
        o_ = idx[np.argsort(t_fill[idx], kind='stable')]
        cv = vol_node[o_]
        vr = float(cv.sum())
        if vr > 0:
            fr_ = (np.cumsum(cv) - 0.5 * cv) / vr
        else:
            fr_ = (np.arange(len(o_)) + 0.5) / max(len(o_), 1)
        x[o_] = x_c + (1.0 - x_c) * np.clip(fr_, 0.0, 1.0)
    else:
        T_sim = max(float(t_fill.max()), 1e-300)
        x = np.clip(t_adj / T_sim, 0.0, 1.0)
    x = np.clip(np.nan_to_num(x, nan=1.0, posinf=1.0, neginf=0.0), 0.0, 1.0)

    # ---------- Verdichtung aus dem erstarrten Anteil (Materialblatt 8) ----------
    T0 = t_v * 1.0224
    age = np.clip(T0 - x * T0, 0.0, None)
    dl = 0.73 * np.sqrt(_ALPHA * age)
    fz = np.minimum(1.0, 2.0 * dl / np.maximum(h_node, 1e-6))
    ff = 100.0 * 0.6 * float(np.sum(vol_node * fz)) / Vtot
    S = float(np.interp(math.log(max(ff, 1e-4)),
                        np.log([0.05, 0.25, 0.75, 1.5, 3.0, 6.0, 15.0]),
                        [1.1, 1.65, 2.23, 2.52, 2.84, 3.17, 3.6])) / 100.0

    # ---------- Umrechnung in Zeiten ----------
    # Massenbilanz: der fehlende Anteil ist von Anfang an gleich groß,
    # also t = (1 + S) * t_vorgabe * x. Nach dem Umschalten läuft es langsamer:
    # im Mittel 0.27 % der Zeit für die letzten 0.23 % des Volumens.
    kap = 0.27 / 0.23
    a = (1.0 + S) / (u + kap * (1.0 - u))
    t_out = t_v * a * np.where(x <= u, x, u + kap * (x - u))
    t_out[start] = 0.0
    t_out = np.nan_to_num(t_out, nan=t_v, posinf=t_v * 1.05, neginf=0.0)
    return t_out.astype(float)
