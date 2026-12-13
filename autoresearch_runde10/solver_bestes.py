import math
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.spatial import cKDTree
from scipy.special import erf, erfcx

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

# ---------- Runde 8: Rechenbudget der Füllsimulation (Modulkonstante) ----------
_BUDGET = 1.0e12

# ---------- Runde 6: Haftung an der Wand in dicken, aufgelösten Bereichen ----------
# Schalter für Ä1 und Ä2. Bei False gilt form_e = 1 und w_form_n = 0 (genau Runde 5.1).
_PSI_FORM = True
_F_MIN = 0.15        # empirisch: hält reine Wandelemente füllbar, begrenzt den Kontrast
_F_MAX = 1.3         # strukturviskoses Profil: Maximum/Mittel = (2n+1)/(n+1) = 1.25
_LAGEN_0 = 2.5       # unter so vielen Elementlagen über die Dicke: keine Wirkung
_LAGEN_1 = 5.0       # ab so vielen Lagen: volle Wirkung
_FORM_QUELL = 0.5    # Ä2: Rücknahme der Quellströmungs-Korrektur, wo Ä1 wirkt

# ---------- Iteration 4: Lagenmaß aus der Elementhöhe ----------
# Befund (13 Teile): Die Netze sind geschichtet, die inneren Knoten liegen bei 0.1, 0.2, ... 0.5
# der Wanddicke, also etwa 10 Lagen flacher Tetraeder über die Dicke. Das bisherige Lagenmaß
# h / a (a = Kante des volumengleichen regulären Tetraeders) ergibt dafür nur 3 bis 6, weil die
# Tetraeder flach sind. Geometrisch richtig ist die kleinste Höhe des Tetraeders (quer zur Lage):
# a = kleinste Höhe / 0.8165 (beim regulären Tetraeder ist Höhe = 0.8165 * Kante, das Maß bleibt
# dort gleich). Mit _LAGEN_HOEHE = False gilt das Maß von Runde 6.
# Gemessen in der Sandbox (4 schwache Teile): neutral (3.23 / 2.49 / 3.29 / 2.83 statt
# 3.21 / 2.51 / 3.29 / 2.85), auf den guten Teilen ungeprüft, deshalb aus.
_LAGEN_HOEHE = False

# ---------- Runde 7: gemeinsame Definitionen (wie in der Auswertung) ----------
_REG_RADIUS = 0.75   # regionale Dicke: Median im Umkreis 0.75 * typische Dicke
_REG_K = 32          # höchstens so viele Knoten im Umkreis gehen in den Median ein
_REG_ZIEL = 24       # Ausdünnung der Stichprobe auf etwa so viele Knoten je Umkreis
_KANTE_GRENZE = 0.6  # Kante/Ecke: Knotendicke unter 0.6 * regionale Dicke

# ---------- Runde 7, Baustein A: Eintrittszonen ----------
# Mit _ZONEN = False und _STUFEN = False kommt genau Runde 6.1 heraus.
_ZONEN = True
# Querleitfähigkeit in der Zone, hergeleitet aus Fluss ~ cos^2(theta):
# Tensor k*(beta*I + (1-beta)*d d^T) gibt Fluss pro Raumwinkel
# ~ (cos^2 + sin^2/beta)^(-3/2), Mittel über die Halbkugel = beta; cos^2 hat 1/3.
# Probe über die Blasenform r^3 ~ cos^2: halbe Breite/Tiefe = 0.571, sqrt(1/3) = 0.577.
_ZONEN_BETA = 1.0 / 3.0
_ZONEN_R0 = 0.6          # A2: volle Wirkung bis 0.6 Wanddicken (Einlauflänge 0.62 h)
_ZONEN_R1 = 1.0          # A2: keine Wirkung ab 1.0 Wanddicken
_ZONEN_SPRUNG = 1.5      # A1: Dickensprung der Mündung
_ZONEN_GEGEN_0 = 1.0     # A2b: Gegenwand näher als 1 Öffnungsbreite: keine Zone
_ZONEN_GEGEN_1 = 2.0     # A2b: ab 2 Öffnungsbreiten: volle Zone
_ZONEN_EIN_0 = 0.1       # Zufluss von der dünnen Seite: Anstieg der Wegstrecke je Kantenlänge
_ZONEN_EIN_1 = 0.4
_ZONEN_K = 6             # Glättung über so viele nächste Grenzknoten
_ZONEN_MIN_KANTEN = 6    # so viele Sprungkanten braucht eine Mündung mindestens
_ZONEN_QUELL = 0.5       # A4: Rücknahme der Quellströmungs-Korrektur in der Zone (wie _FORM_QUELL)

# ---------- Runde 7, Baustein B: Stufen nach relativer Dicke ----------
# Empirisch kalibriert an 50 Entwicklungsteilen (über die Konstanten messbar).
# Runde 9, C: neue Regel nur in dünnen Wänden (regionale Dicke unter _STUFEN_H_MAX).
_STUFEN = True
_STUFEN_NEU = True       # Runde 9: mit False gilt die Regel aus Runde 8 (0.97)
_STUFEN_G1 = 0.7         # relative Dicke darunter: dünn
_STUFEN_G2 = 0.85        # relative Dicke ab hier: Rest
_STUFEN_DUENN = 0.6      # Runde 9: Faktor auf die Leitfähigkeit dünner Bereiche (bremst)
_STUFEN_MITTEL = 0.8     # Runde 9: Faktor von _STUFEN_G1 bis _STUFEN_G2
_STUFEN_H_MAX = 2.7      # Runde 9: nur unter dieser regionalen Dicke (mm)
_STUFEN_DUENN_ALT = 0.97 # Regel aus Runde 8 (nur bei _STUFEN_NEU = False)
_STUFEN_KANTE = 1.0      # Faktor für Kanten und Ecken, zunächst neutral (keine Wirkung)
# Iteration 4: Die Stufen bremsen bisher jeden Bereich, der dünner ist als der Median des Teils,
# auch wenn die Schmelze dort nie aus einer dickeren Wand kommt (00010789: Anspritzpunkt in der
# dünnen Wand, dünne Wände 6 Punkte zu spät, ohne Stufen 2.25 statt 2.51 %). Neu: Zusätzlich wird
# die relative Dicke gegenüber der größten regionalen Dicke stromauf gebildet (beim Füllen
# mitgeführt), mit denselben Grenzen und Faktoren; es gilt der schwächere der beiden Faktoren.
# Keine neue Konstante. Mit _STUFEN_STROMAUF = False gilt die Regel von Runde 9.
_STUFEN_STROMAUF = True

# ---------- Runde 8, Baustein A: Strang am Anspritzpunkt (Runde 9: Ei) ----------
# Mit _STRANG = False und _SCHICHT_LANG = False kommt genau Runde 7 heraus.
# Alle Längen hier in mm (im Solver wird in m gerechnet, Umrechnung mit 1e-3).
_STRANG = True
_STRANG_H_MIN = 9.0      # A1: rohe Kugeldicke am Anspritzknoten mindestens (mm)
_STRANG_REL_MIN = 1.44   # A1: regionale Dicke am Anspritzknoten / Median mindestens
_STRANG_N_MIN = 20       # A1: Knoten im Umkreis _STRANG_R_ZAEHL (Anspritzknoten zählt mit)
_STRANG_R_ZAEHL = 1.0    # A1: Umkreis für n1 (mm)
_STRANG_FREI_MIN = 1.5   # A1 (Runde 9): freie Länge mindestens so viele hA
_STRANG_R_ACHSE = 1.5    # A3: Knoten näher als so an der Achse zählen zur freien Länge (mm)
_STRANG_LUECKE = 2.5     # A3: Lücke in den sortierten s-Werten = Gegenwand (mm)
_STRANG_L_MAX = 20.0     # A3: größte Stranglänge (mm)
_STRANG_L_MIN = 5.0      # A3: darunter kein Strang (mm)
_EI_MITTE = 0.5          # A4 (Runde 9): Mittelpunkt des Eis bei 0.5 L auf der Achse
_EI_A = 0.6              # A4 (Runde 9): Halbachse längs = 0.6 L
_EI_R = 8.5              # A4 (Runde 9): Radius des Eis (mm)
_EI_C = 3.0              # A5 (Runde 9): Reihenfolge key = s/L + _EI_C * (rho/R)^2
_STRANG_S_RUECK = 0.2    # A4: Knoten bis so weit hinter dem Anspritzknoten zählen mit (mm)
_STRANG_N_WOLKE = 20     # A4: Wolke braucht mindestens so viele Knoten
_STRANG_V_MAX = 0.30     # A4: Wolke höchstens dieser Anteil am Volumen

# ---------- Runde 8, Baustein B: stärkere Randschicht bei langer Füllzeit ----------
_SCHICHT_LANG = True
_SCHICHT_T0 = 2.0        # bis zu dieser Füllzeit (s) wie Runde 7 (Runde 9: 2 s statt 1 s)
_SCHICHT_T1 = 3.0        # ab dieser Füllzeit (s) voller Faktor
_SCHICHT_FAK = 2.0       # Faktor auf delta bei langer Füllzeit


# ---------- Iteration 1: abgekühlte Wandschicht in der Fluidität des Spalts ----------
# Hergeleitet (Formelsammlung 5, 6, 7b; verallgemeinertes Hele-Shaw-Modell):
# Durchfluss je Breite q = 2 * Integral z' * gamma(tau(z'), T(z')) dz', tau = G * z',
# Temperaturprofil an der Wand aus der Wärmeleitung mit Wärmeübergang HTC,
# Einwirkzeit = Zeit seit die Front die Stelle erreicht hat, begrenzt durch die
# Lévêque-Schicht (heiße Schmelze kommt mit der Strömung nach).
# Mit _WANDSCHICHT = False gilt der Rechenweg von Runde 9.
_WANDSCHICHT = False     # Iteration 1: gemessen gleich gut wie die Stufen (kein Gewinn), deshalb aus
_WAND_LAGEN = 0          # 0: stetiges Profil; N > 0: Profil auf N Lagen über die Dicke gemittelt
_WAND_OHNE_KUEHL = True  # mittlere Abkühlung (cool) entfällt, sie steckt im Profil
_T_FEST = 407.15         # Übergangstemperatur (Materialblatt): darunter fließt nichts
_LEV = 1.02              # Lévêque: k/h_x = 1.857 (alpha x / gamma_w)^(1/3), x/gamma_w = a h / 6


def _cross_u(sig):
    """Löst u / (1 + u^(1-n)) = sig nach u (u = eta0*gamma/TAUS, sig = tau/TAUS).
    Newton in log u, Start an der unteren Schranke max(sig, sig^(1/n))."""
    sig = np.clip(np.asarray(sig, dtype=float), 1e-12, 1e8)
    ls = np.log(sig)
    lu = np.maximum(ls, ls / _N)
    for _ in range(60):
        w = np.exp((1.0 - _N) * lu)
        f = lu - np.log1p(w) - ls
        fp = 1.0 - (1.0 - _N) * w / (1.0 + w)
        lu = lu - f / fp
    return np.exp(lu)


def _wandschicht_tabelle():
    """Tabelle F(t_eff, h, tau_w): Durchfluss im Spalt mit abgekühlter Wandschicht
    geteilt durch den isothermen Durchfluss bei gleichem Druckgefälle.
    Liefert (F, lt0, dlt, lh0, dlh, ls0, dls) mit gleichmäßigen Gittern in log."""
    nt, nh, ns, nz = 29, 25, 17, 96
    lt = np.linspace(math.log(1e-4), math.log(100.0), nt)
    lh = np.linspace(math.log(1e-4), math.log(4e-2), nh)
    ls = np.linspace(math.log(3e2), math.log(3e6), ns)
    k = (np.arange(nz) + 0.5) / nz
    xi = k ** 2                  # Abstand von der Wand / (h/2), dichter an der Wand
    wq = 2.0 * k / nz            # d xi
    t = np.exp(lt)[:, None, None]
    h = np.exp(lh)[None, :, None]
    z = 0.5 * h * xi[None, None, :]
    sq = np.sqrt(_ALPHA * t)
    Hh = _HC / _KL

    def theta(zz):
        ze = zz / (2.0 * sq)
        return erf(ze) + np.exp(-ze ** 2) * erfcx(ze + Hh * sq)

    th = np.clip(theta(z) + theta(h - z) - 1.0, 0.0, 1.0)      # beide Wände
    nl = int(_WAND_LAGEN)
    if nl >= 2:
        li = np.minimum((xi * (nl / 2.0)).astype(int), max(nl // 2 - 1, 0))
        for l_ in range(int(li.max()) + 1):
            m_ = li == l_
            if m_.any():
                mw = (th[:, :, m_] * wq[m_]).sum(axis=2) / wq[m_].sum()
                th[:, :, m_] = mw[:, :, None]
    T = _TW + (_TM - _TW) * th                                  # (nt, nh, nz)
    e0 = _D1 * np.exp(-_A1 * (T - _D2) / (_A2 + T - _D2))
    fl = np.where(T > _T_FEST, _ETA0 / e0, 0.0)                 # gamma / gamma_isotherm
    tw = np.exp(ls)[:, None]
    u = _cross_u(tw * (1.0 - xi)[None, :] / _TAUS)              # (ns, nz)
    g = u * ((1.0 - xi) * wq)[None, :]                          # z' * gamma_iso * d xi
    q_iso = g.sum(axis=1)                                       # (ns,)
    q = np.einsum('thz,sz->ths', fl, g)
    F = q / np.maximum(q_iso, 1e-300)[None, None, :]
    F = np.clip(np.nan_to_num(F, nan=1.0, posinf=1.0, neginf=0.0), 0.0, 1.0)
    return (F, float(lt[0]), float(lt[1] - lt[0]), float(lh[0]), float(lh[1] - lh[0]),
            float(ls[0]), float(ls[1] - ls[0]))


def _wandschicht_faktor(tab, t_eff, h, tau):
    """Trilineare Interpolation der Tabelle in (log t_eff, log h, log tau_w).
    Unter der kleinsten Tabellenzeit läuft der Faktor mit sqrt(t) gegen 1."""
    F, lt0, dlt, lh0, dlh, ls0, dls = tab
    nt, nh, ns = F.shape
    t_eff = np.maximum(np.nan_to_num(np.asarray(t_eff, dtype=float), nan=0.0,
                                     posinf=1e9, neginf=0.0), 0.0)
    a = np.clip((np.log(np.maximum(t_eff, 1e-300)) - lt0) / dlt, 0.0, nt - 1.000001)
    b = np.clip((np.log(np.maximum(h, 1e-300)) - lh0) / dlh, 0.0, nh - 1.000001)
    c = np.clip((np.log(np.maximum(tau, 1e-300)) - ls0) / dls, 0.0, ns - 1.000001)
    ia = a.astype(np.int64)
    ib = b.astype(np.int64)
    ic = c.astype(np.int64)
    fa = a - ia
    fb = b - ib
    fc = c - ic
    r = np.zeros(len(a))
    for da, wa in ((0, 1.0 - fa), (1, fa)):
        for db, wb in ((0, 1.0 - fb), (1, fb)):
            for dc, wc in ((0, 1.0 - fc), (1, fc)):
                r += wa * wb * wc * F[ia + da, ib + db, ic + dc]
    t_min = math.exp(lt0)
    klein = t_eff < t_min
    if klein.any():
        r = np.where(klein, 1.0 + (r - 1.0) * np.sqrt(t_eff / t_min), r)
    return r


# ---------- Iteration 1: erstarrter Anteil mit Wärmeübergang ----------
# Die Verdichtung S folgt laut Materialblatt 8 dem erstarrten Anteil. Bisher wurde die
# Schichtdicke mit 0.73*sqrt(alpha*t) (Wand sofort auf 45 °C) und einem Faktor 0.6
# geschätzt. Mit dem Wärmeübergang HTC = 5000 W/(m²K) unterschreitet die Oberfläche
# 134 °C erst nach etwa 0.04 s; bei kurzen Füllzeiten ist der erstarrte Anteil also
# fast null. Hergeleitet, keine neue Konstante; der Faktor 0.6 entfällt.
_ERSTARRT_HTC = True

# ---------- Iteration 2: freier Strang hinter einer Erweiterung (dynamisch) ----------
# Befund an 00010912 (Stab 5x5 mm mündet in Würfel 19 mm): Moldflow füllt den Würfel nicht als
# Halbkugel von der Mündung aus, sondern als Strang in Richtung der Zuströmung (Spitze nach
# 10 % des Volumens 15 mm weit), danach radial von der Achse nach außen. Physik: Ein freier
# Strang trägt keine Spannung (Stokes, freie Oberfläche), er behält Richtung und Breite der
# Zuströmung; Darcy mit einer Zahl je Element breitet sich dagegen nach allen Seiten aus.
# Umsetzung ohne Mündungserkennung: Jeder Knoten bekommt beim Füllen eine Strombreite b
# (stromauf übernommen, wächst mit _STROM_C je Weglänge, höchstens die lokale Wanddicke) und
# eine Richtung d (im freien Strang von stromauf übernommen, sonst die Fließrichtung).
# Wo die Wanddicke deutlich größer ist als die Strombreite, ist die Leitfähigkeit quer zu d
# um _STROM_BETA kleiner (Tensor wie in den Eintrittszonen von Runde 7).
# Mit _STROM = False gilt der Rechenweg von Iteration 1.
_STROM = True
_STROM_C = 0.15          # empirisch (nur an 00010912 eingestellt): Zunahme der Strombreite je Weglänge
_STROM_BETA = 0.05       # empirisch (nur an 00010912 eingestellt): Querleitfähigkeit im freien Strang
_STROM_F0 = 1.2          # Wanddicke / Strombreite darunter: kein Strang (wie w_dick in _zonen)
_STROM_F1 = 1.5          # ab hier voller Strang (= _ZONEN_SPRUNG)
_STROM_FADE = True       # Strang klingt ab, sobald die Umgebung (Umkreis etwa 0.75 h) gefüllt ist
_STROM_FADE_0 = 0.05     # ungefüllter Anteil der Umgebung darunter: kein Strang mehr
_STROM_FADE_1 = 0.25     # ungefüllter Anteil ab hier: voller Strang
_STROM_ANSPRITZ_0 = 1.0  # empirisch: im Hohlraum des Anspritzpunkts (Abstand < 1.0 R_g) kein Strang,
_STROM_ANSPRITZ_1 = 1.5  # voll ab 1.5 R_g; dort gilt die Anspritzbehandlung (Zone oder Ei)


# ---------- Iteration 3: Eintrittsverlust hinter einer Erweiterung (dünn nach dick) ----------
# Befund: Dicke Massen, die aus einer dünnen Wand gespeist werden, füllt der Solver zu früh
# (00010392: dick -1.7 Punkte, Platte daneben +2.2), allgemein sind Bereiche an starken
# Dickensprüngen 0.7 bis 1.3 Punkte zu früh. Ursache: Die Spaltformel setzt hinter dem Sprung
# sofort die volle Dicke an (Leitfähigkeit ~ h^2), die Erweiterung hat dann fast keinen
# Widerstand. In der Stokes-Strömung weitet sich der Strom erst allmählich auf.
# Herleitung: Stokes-Strömung durch einen Schlitz der Breite b (Sampson/Hasimoto):
# dp = 32 eta q / (pi b^2), je Seite die Hälfte. Verglichen mit dem Spalt (dp/L = 12 eta q / b^3)
# ist das eine Zusatzlänge von 32 / (24 pi) * b = 0.424 b je Seite. Ein Strom, dessen Breite mit
# db/ds = C wächst und der wie ein Spalt der Breite b leitet (~ b^3), ergibt die Zusatzlänge
# b / (2 C) * (1 - (b/h)^2); Gleichsetzen für h >> b liefert C = 1 / (2 * 0.424) = 1.18.
# Umsetzung: Jeder Knoten bekommt beim Füllen eine Strombreite bx (Mittel der stromauf
# gefüllten Nachbarn plus C mal Vorrücken in Fließrichtung, höchstens die Wanddicke). Die
# Leitfähigkeit des Elements wird mit (bx/h)^3 multipliziert. Nicht im freien Strang
# (Iteration 2, dort gibt es keine Wandreibung) und nicht in den Eintrittszonen (Runde 7).
# In der Blase am Anspritzpunkt (Abstand kleiner als die lokale Wanddicke, begrenzt durch die
# freie Tiefe entlang der Wandnormale) gilt bx = h.
# Mit _EXPANSION = False gilt der Rechenweg von Iteration 2.
_EXPANSION = True
_EXP_C = 1.18            # hergeleitet (Schlitzströmung nach Sampson/Hasimoto), siehe oben
_EXP_POT = 3.0           # hergeleitet: Durchfluss je Breite im Spalt ~ b^3
_EXP_MIN = 0.15          # numerische Schranke für bx/h (hält die Matrix gut konditioniert)


# ---------- Iteration 5: Quellströmung in der Masse am Anspritzpunkt ----------
# Befund an 00010432 (Anspritzpunkt 1.5 mm neben der Stirnwand einer rund 15 mm dicken Masse):
# Moldflow füllt zuerst den Kern der Masse und lässt die wandnahen Ränder und den dünner
# werdenden Arm daneben lange liegen (Arm bei 25 bis 48 % der Füllzeit, Solver 10 bis 25 %).
# Der Solver füllt kugelförmig um den Anspritzpunkt.
# Herleitung: Stokes-Strömung aus einer Punktquelle in einer haftenden Wand:
# v_r = 3 Q cos^2(theta) / (2 pi r^2), p = eta Q (3 cos^2(theta) - 1) / (pi r^3).
# Eine Darcy-Strömung mit der Leitfähigkeit k = c z^2 / eta (z = Wandabstand) hat genau diese
# Lösung: p = A / r^3 ergibt v_r = 3 c A cos^2(theta) / (eta r^2) und v_theta = 0. Der Vergleich
# der Drücke liefert c = 0.25 (auf der Achse) bis 0.625 (mit dem Fluss gewichtet). c = 0.5
# schließt in Spaltmitte (z = h/2) stetig an das Spaltprofil an (psi_max = h^2/8). Das
# Spaltprofil psi = z (h - z) / 2 gilt für ausgebildete Strömung, nahe der Wand ist z^2/2 viel
# kleiner: Ränder und Ecken einer Masse bekommen aus der Quelle fast nichts.
# Umsetzung: kel = min(kel, c d^2 / eta), d = Abstand zur nächsten Wand (Elementmittel von d^2),
# in der Umgebung des Anspritzpunkts (Abstand unter _ENTW_R0 bis _ENTW_R1 mal lokale Dicke,
# die lokale Dicke begrenzt durch die freie Tiefe wie in Iteration 3), und nur wenn am
# Anspritzpunkt eine Masse liegt (_masse_verhaeltnis über _ENTW_V0).
# Mit _ENTWICKLUNG = False gilt der Rechenweg von Iteration 4.
_ENTWICKLUNG = True
_ENTW_C = 0.5            # hergeleitet (siehe oben); gemessen an 00010432: 0.25 schlechter, 0.625 gleich
_ENTW_MIN = 0.05         # numerische Schranke: Wandelemente bleiben füllbar
_ENTW_R0 = 2.0           # empirisch (nur an 00010432 eingestellt): volle Wirkung bis 2 lokale Dicken
_ENTW_R1 = 3.0           # empirisch (nur an 00010432 eingestellt): keine Wirkung ab 3 lokalen Dicken
_ENTW_V0 = 2.0           # empirisch (Sicherheitsgrenze): Masse / Wanddicke am Anspritzknoten darunter:
_ENTW_V1 = 3.0           # keine Wirkung, ab hier volle Wirkung. Nur an 00010432 (Wert 3.7) geprüft;
#                          bei Werten bis 1.5 deckt die Anspritzzone (Runde 7) den Einlauf ab.
_ENTW_AUFLOESUNG = False # True: nur wo das Netz die Dicke auflöst (Lagenmaß wie in Runde 6)


def _masse_verhaeltnis(P, start, h_node, dA, hA, frei):
    """Iteration 5: Dicke der Masse entlang der Wandnormale am Anspritzpunkt (90-%-Wert der
    Knotendicke, Knoten näher als _STRANG_R_ACHSE an der Achse, bis zur freien Tiefe) geteilt
    durch die Wanddicke am Anspritzknoten. Platte: etwa 1."""
    try:
        hA = float(hA)
        frei = float(frei)
        if not (np.isfinite(hA) and hA > 0 and np.isfinite(frei) and frei > 0):
            return 1.0
        relv = P - P[int(start)]
        s = relv @ np.asarray(dA, dtype=float)
        rho2 = np.maximum(np.einsum('ij,ij->i', relv, relv) - s ** 2, 0.0)
        achse = np.isfinite(s) & np.isfinite(rho2) & (s >= 0.0) & (s <= frei) \
            & (rho2 < (_STRANG_R_ACHSE * 1e-3) ** 2)
        if int(achse.sum()) < 3:
            return 1.0
        v = float(np.percentile(np.asarray(h_node, dtype=float)[achse], 90)) / hA
        return v if np.isfinite(v) else 1.0
    except Exception:
        return 1.0


def _anspritz_geometrie(P, start, h_node, R_roh):
    """Iteration 3: Wandnormale am Anspritzpunkt (wie in _zonen), Wanddicke hA am Anspritzknoten
    und freie Tiefe entlang der Normale (wie in _strang, A3, mindestens hA).
    Liefert (dA, hA, frei) oder None."""
    if R_roh is None:
        return None
    start = int(start)
    bn = np.asarray(R_roh['bn'])
    nb = np.asarray(R_roh['nb'], dtype=float)
    okn = np.asarray(R_roh['okn'], dtype=bool)
    xb = np.asarray(R_roh['xb'], dtype=float)
    k = int(np.searchsorted(bn, start))
    hA = float(np.asarray(h_node, dtype=float)[start])
    if not (k < len(bn) and int(bn[k]) == start and bool(okn[k]) and np.isfinite(hA) and hA > 0):
        return None
    d0v = nb[k].copy()
    db = np.linalg.norm(xb - P[start], axis=1)
    nah = (db <= 0.5 * hA) & okn & ((nb @ d0v) > 0.0)
    dv = nb[nah].sum(axis=0) if nah.any() else d0v
    ln = float(np.linalg.norm(dv))
    dA = dv / ln if (np.isfinite(ln) and ln > 1e-9) else d0v
    if not (np.all(np.isfinite(dA)) and abs(float(np.linalg.norm(dA)) - 1.0) < 1e-6):
        return None
    relv = P - P[start]
    dist = np.linalg.norm(relv, axis=1)
    s = relv @ dA
    rho2 = np.maximum(dist ** 2 - s ** 2, 0.0)
    achse = np.isfinite(s) & np.isfinite(rho2) & (s >= 0.0) & (rho2 < (_STRANG_R_ACHSE * 1e-3) ** 2)
    sa = np.sort(s[achse])
    frei = hA
    if len(sa):
        luecke = np.nonzero(np.diff(sa) > _STRANG_LUECKE * 1e-3)[0]
        fr_ = float(sa[int(luecke[0])]) if len(luecke) else float(sa[-1])
        if np.isfinite(fr_):
            frei = max(hA, fr_)
    return dA, hA, frei


def _erstarrte_tiefe(t):
    """Tiefe (m), bis zu der die Schmelze nach der Kontaktzeit t unter 134 °C liegt.
    Halbraum mit Wärmeübergang: theta(z,t) = erf(zeta) + exp(-zeta^2)*erfcx(zeta + H*sqrt(alpha t)),
    zeta = z / (2 sqrt(alpha t)), H = HTC / k, theta = (T - T_wand) / (T_masse - T_wand)."""
    t = np.maximum(np.nan_to_num(np.asarray(t, dtype=float), nan=0.0, posinf=100.0,
                                 neginf=0.0), 0.0)
    tt = np.exp(np.linspace(math.log(1e-3), math.log(100.0), 240))
    sq = np.sqrt(_ALPHA * tt)
    Hh = _HC / _KL
    th_f = (407.15 - _TW) / (_TM - _TW)

    def theta(z):
        ze = z / (2.0 * sq)
        return erf(ze) + np.exp(-ze ** 2) * erfcx(ze + Hh * sq)

    lo = np.zeros_like(tt)
    hi = 0.75 * sq               # isotherme Wand: 0.73*sqrt(alpha t) ist die obere Schranke
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        kalt = theta(mid) < th_f
        lo = np.where(kalt, mid, lo)
        hi = np.where(kalt, hi, mid)
    tief = np.where(theta(np.zeros_like(tt)) < th_f, lo, 0.0)
    return np.interp(t, tt, tief, left=0.0)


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


def _lagen_laenge(vol_, a_lage):
    """Iteration 4: Länge je Element für das Lagenmaß N = h / a.
    Runde 6: a = Kante des volumengleichen regulären Tetraeders. Iteration 4: höchstens
    kleinste Höhe / 0.8165 (a_lage), damit flache Tetraeder als Lagen zählen."""
    a_e = np.cbrt(8.485 * np.asarray(vol_, dtype=float))
    if _LAGEN_HOEHE and a_lage is not None:
        try:
            al = np.asarray(a_lage, dtype=float)
            if al.shape == a_e.shape:
                ok = np.isfinite(al) & (al > 0)
                a_e = np.where(ok, np.minimum(al, a_e), a_e)
        except Exception:
            pass
    return a_e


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


def _form_faktor(T4, vol, psi_e, cb, h_e, w_e, glatt, n, a_lage=None):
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
    a_e = _lagen_laenge(vol_, a_lage)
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


# ====================== Runde 7: neue Hilfsfunktionen ======================

def _kd_query(tree, X, k, r=None):
    """k nächste Nachbarn, immer als Felder der Form (m, k)."""
    X = np.asarray(X, dtype=float)
    m = len(X)
    k = int(k)
    if m == 0:
        return np.zeros((0, k)), np.zeros((0, k), dtype=np.int64)
    kw = {'k': k}
    if r is not None:
        kw['distance_upper_bound'] = float(r)
    try:
        d, i = tree.query(X, workers=-1, **kw)
    except Exception:
        d, i = tree.query(X, **kw)
    return (np.asarray(d, dtype=float).reshape(m, k),
            np.asarray(i, dtype=np.int64).reshape(m, k))


def _median_knn(tree, hs, X, r):
    """Median von hs über die (höchstens _REG_K nächsten) Baumknoten im Umkreis r."""
    m = len(X)
    ns = len(hs)
    k = int(min(_REG_K, ns))
    if m == 0 or k < 1:
        return np.full(m, np.nan), np.zeros(m, dtype=np.int64)
    d, i = _kd_query(tree, X, k, r)
    valid = np.isfinite(d) & (i >= 0) & (i < ns)
    vals = np.where(valid, hs[np.clip(i, 0, ns - 1)], np.inf)
    vals = np.sort(vals, axis=1)
    c = valid.sum(axis=1).astype(np.int64)
    rows = np.arange(m)
    lo = np.clip((c - 1) // 2, 0, k - 1)
    hi = np.clip(c // 2, 0, k - 1)
    med = 0.5 * (vals[rows, lo] + vals[rows, hi])
    med = np.where(c > 0, med, np.nan)
    return med, c


def _dicke_regional(P, hn):
    """Regionale Dicke je Knoten: Median der Knotendicke über die Knoten im Umkreis
    von _REG_RADIUS * typische Dicke (typische Dicke = Median der Knotendicke).
    Bei dichten Netzen läuft der Median über eine feste, zufällige Stichprobe.
    Liefert (hr [n], typ) oder None."""
    n = len(P)
    h = np.asarray(hn, dtype=float)
    ok = np.isfinite(h) & (h > 0) & np.all(np.isfinite(P), axis=1)
    nok = int(ok.sum())
    if nok < 10:
        return None
    typ = float(np.median(h[ok]))
    if not np.isfinite(typ) or typ <= 0:
        return None
    r = _REG_RADIUS * typ
    iok = np.nonzero(ok)[0]
    Pk = P[iok]
    hk = h[iok]
    tree = cKDTree(Pk)
    rs = np.random.RandomState(12345)
    npr = int(min(nok, 1000))
    pr = rs.choice(nok, size=npr, replace=False)
    try:
        cnt = np.asarray(tree.query_ball_point(Pk[pr], r, return_length=True), dtype=float)
    except Exception:
        pr = pr[:300]
        lst = tree.query_ball_point(Pk[pr], r)
        cnt = np.array([len(l) for l in lst], dtype=float)
    c90 = float(np.percentile(cnt, 90)) if len(cnt) else 1.0
    if not np.isfinite(c90):
        c90 = 1.0
    step = int(max(1, math.ceil(c90 / float(_REG_ZIEL))))
    if step > 1:
        ns = int(max(nok // step, min(nok, 200)))
        sub = np.sort(rs.permutation(nok)[:ns])
        tree_s = cKDTree(Pk[sub])
        hs = hk[sub]
    else:
        tree_s = tree
        hs = hk
    Pq = np.nan_to_num(P, nan=0.0, posinf=0.0, neginf=0.0)
    hr = np.full(n, np.nan)
    cn = np.zeros(n, dtype=np.int64)
    CH = 100000
    for s0 in range(0, n, CH):
        med, c = _median_knn(tree_s, hs, Pq[s0:s0 + CH], r)
        hr[s0:s0 + CH] = med
        cn[s0:s0 + CH] = c
    if step > 1:
        # Wo die Stichprobe zu dünn ist: alle Knoten im Umkreis nehmen.
        wenig = np.nonzero(cn < 5)[0]
        for s0 in range(0, len(wenig), CH):
            idx = wenig[s0:s0 + CH]
            med, c = _median_knn(tree, hk, Pq[idx], r)
            nimm = c > 0
            hr[idx[nimm]] = med[nimm]
    ers = np.where(ok, h, typ)
    bad = ~(np.isfinite(hr) & (hr > 0))
    hr[bad] = ers[bad]
    hr = np.where(np.isfinite(hr) & (hr > 0), hr, typ)
    return hr, typ


def _stufen_faktor(T4, hn, hr):
    """Baustein B: Faktor auf die Leitfähigkeit je Element nach relativer Dicke
    (regionale Dicke / Median der regionalen Dicken). Kanten: eigener Faktor.
    Runde 9, C: gebremst wird nur in dünnen Wänden (regionale Dicke des Elements
    unter _STUFEN_H_MAX): Faktor _STUFEN_DUENN unter _STUFEN_G1, _STUFEN_MITTEL von
    _STUFEN_G1 bis _STUFEN_G2, sonst 1. Mit _STUFEN_NEU = False die Regel aus Runde 8."""
    M = len(T4)
    hr_ = np.asarray(hr, dtype=float)
    hn_ = np.asarray(hn, dtype=float)
    okr = np.isfinite(hr_) & (hr_ > 0)
    if not okr.any():
        return np.ones(M)
    med_r = float(np.median(hr_[okr]))
    if not np.isfinite(med_r) or med_r <= 0:
        return np.ones(M)
    rel = np.where(okr, hr_ / med_r, 1.0)
    rel_e = np.nan_to_num(rel[T4].mean(axis=1), nan=1.0, posinf=1.0, neginf=1.0)
    fak = np.ones(M)
    if _STUFEN_NEU:
        # Runde 9, C: regionale Dicke des Elements (Mittel der vier Knoten), in m
        h_max = float(_STUFEN_H_MAX) * 1e-3
        hreg = np.where(okr, hr_, med_r)
        h_reg_e = np.nan_to_num(hreg[T4].mean(axis=1), nan=1e30, posinf=1e30, neginf=1e30)
        duenne_wand = h_reg_e < h_max
        fak = np.where(duenne_wand & (rel_e < _STUFEN_G1), float(_STUFEN_DUENN), fak)
        fak = np.where(duenne_wand & (rel_e >= _STUFEN_G1) & (rel_e < _STUFEN_G2),
                       float(_STUFEN_MITTEL), fak)
    else:
        # Regel aus Runde 8
        fak = np.where(rel_e < _STUFEN_G1, float(_STUFEN_DUENN_ALT), fak)
    if float(_STUFEN_KANTE) != 1.0:
        kante = okr & np.isfinite(hn_) & (hn_ < _KANTE_GRENZE * hr_)
        kfrac = kante[T4].mean(axis=1)
        fak = fak * (1.0 + kfrac * (float(_STUFEN_KANTE) - 1.0))
    fak = np.nan_to_num(fak, nan=1.0, posinf=1.0, neginf=1.0)
    return np.clip(fak, 0.5, 1.5)


def _zonen(P, T4, vol, start, h_e, h_node, hn, hr, typ, R_roh, r_of, c_of, offmask,
           mit_anspritz=True, a_lage=None):
    """Baustein A: Eintrittszonen. Liefert (w_e [M] in 0..1, d_e [M,3] Einlassrichtung).
    Anspritzzone: um den Anspritzpunkt, Richtung = Wandnormale nach innen.
    Mündungszone: dicke Seite eines Dickensprungs >= _ZONEN_SPRUNG, Richtung von
    dünn nach dick, nur bei Zufluss von der dünnen Seite und freier Gegenrichtung.
    Runde 8, A6: mit mit_anspritz = False entfällt die Anspritzzone (Strang erkannt),
    die Mündungszonen bleiben."""
    n = len(P)
    M = len(T4)
    start = int(start)
    w_e = np.zeros(M)
    d_e = np.zeros((M, 3))
    vol_ = np.maximum(np.nan_to_num(np.asarray(vol, dtype=float),
                                    nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    h_ = np.maximum(np.nan_to_num(np.asarray(h_e, dtype=float),
                                  nan=0.0, posinf=0.0, neginf=0.0), 1e-12)
    # Lagenmaß wie in Runde 6
    a_e = _lagen_laenge(vol_, a_lage)
    a_ok = a_e > 0
    N_e = np.where(a_ok, h_ / np.where(a_ok, a_e, 1.0), 0.0)
    w_res = np.clip((N_e - _LAGEN_0) / (_LAGEN_1 - _LAGEN_0), 0.0, 1.0)
    w_res = np.nan_to_num(w_res, nan=0.0, posinf=0.0, neginf=0.0)
    if not np.any(w_res > 0):
        return w_e, d_e
    cen = P[T4].mean(axis=1)
    r_breite = max(_ZONEN_R1 - _ZONEN_R0, 1e-6)

    # ---------------- Anspritzzone ----------------
    try:
        if mit_anspritz and R_roh is not None:
            bn = np.asarray(R_roh['bn'])
            nb = np.asarray(R_roh['nb'], dtype=float)
            okn = np.asarray(R_roh['okn'], dtype=bool)
            xb = np.asarray(R_roh['xb'], dtype=float)
            k = int(np.searchsorted(bn, start))
            hA = float(h_node[start])
            if k < len(bn) and int(bn[k]) == start and bool(okn[k]) \
                    and np.isfinite(hA) and hA > 0:
                d0v = nb[k].copy()
                db = np.linalg.norm(xb - P[start], axis=1)
                nah = (db <= 0.5 * hA) & okn & ((nb @ d0v) > 0.0)
                dv = nb[nah].sum(axis=0) if nah.any() else d0v
                ln = float(np.linalg.norm(dv))
                dA = dv / ln if (np.isfinite(ln) and ln > 1e-9) else d0v
                dist = np.linalg.norm(cen - P[start], axis=1)
                kern = dist <= _ZONEN_R0 * hA
                vk = float(vol_[kern].sum())
                w_gate = float(np.sum(vol_[kern] * w_res[kern]) / vk) if vk > 0 else 0.0
                if np.isfinite(w_gate) and w_gate > 0 and np.all(np.isfinite(dA)) \
                        and abs(float(np.linalg.norm(dA)) - 1.0) < 1e-6:
                    taper = np.clip((_ZONEN_R1 * hA - dist) / (r_breite * hA), 0.0, 1.0)
                    wA = np.nan_to_num(taper * w_gate, nan=0.0, posinf=0.0, neginf=0.0)
                    w_e = np.clip(wA, 0.0, 1.0)
                    d_e[:] = dA
    except Exception:
        w_e = np.zeros(M)
        d_e = np.zeros((M, 3))

    # ---------------- Mündungszonen ----------------
    try:
        with np.errstate(all='ignore'):
            hr_ = np.nan_to_num(np.asarray(hr, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)
            hn_ = np.nan_to_num(np.asarray(hn, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)
            hk_ = np.nan_to_num(np.asarray(h_node, dtype=float), nan=0.0, posinf=0.0, neginf=0.0)
            rr = r_of[offmask]
            cc = c_of[offmask]
            # Kante dünn (rr) -> dick (cc); der dünne Knoten darf keine Kante/Ecke sein
            jump = (hr_[rr] > 0) & (hr_[cc] >= _ZONEN_SPRUNG * hr_[rr]) \
                & (hn_[rr] >= _KANTE_GRENZE * hr_[rr])
            if int(jump.sum()) >= _ZONEN_MIN_KANTEN:
                ti = rr[jump]
                tj = cc[jump]
                ev = P[tj] - P[ti]
                el = np.linalg.norm(ev, axis=1)
                # Wegstrecke ab Anspritzpunkt: Zufluss von der dünnen Seite?
                wg = np.linalg.norm(P[rr] - P[cc], axis=1) + 1e-12
                Gr = csr_matrix((wg, (rr, cc)), shape=(n, n))
                D = np.asarray(dijkstra(Gr, directed=True, indices=start), dtype=float).ravel()
                dD = D[tj] - D[ti]
                fin = np.isfinite(dD) & np.isfinite(el) & (el > 0)
                ti = ti[fin]
                tj = tj[fin]
                el = el[fin]
                dD = dD[fin]
                eu = ev[fin] / el[:, None]
                if len(tj) >= _ZONEN_MIN_KANTEN and D.shape == (n,):
                    J, pos = np.unique(tj, return_inverse=True)
                    pos = np.asarray(pos).ravel()
                    nj = len(J)
                    cntJ = np.bincount(pos, minlength=nj).astype(float)
                    vJ = np.stack([np.bincount(pos, weights=eu[:, k], minlength=nj)
                                   for k in range(3)], axis=1)
                    gnJ = np.bincount(pos, weights=dD, minlength=nj)
                    glJ = np.bincount(pos, weights=el, minlength=nj)
                    bsJ = np.bincount(pos, weights=hr_[ti], minlength=nj)
                    K = int(max(1, min(_ZONEN_K, nj)))
                    treeJ = cKDTree(P[J])
                    dd, ii = _kd_query(treeJ, P, K)
                    ii = np.clip(ii, 0, nj - 1)
                    d0 = dd[:, 0]
                    i0 = ii[:, 0]
                    b0 = bsJ[i0] / np.maximum(cntJ[i0], 1.0)
                    mk = np.isfinite(dd) & (dd <= (d0 + b0)[:, None])
                    mkf = mk.astype(float)
                    cnt_n = (cntJ[ii] * mkf).sum(axis=1)
                    v_n = (vJ[ii] * mkf[:, :, None]).sum(axis=1)
                    b_n = (bsJ[ii] * mkf).sum(axis=1) / np.maximum(cnt_n, 1e-300)
                    gl_n = (glJ[ii] * mkf).sum(axis=1)
                    G_n = (gnJ[ii] * mkf).sum(axis=1) / np.maximum(gl_n, 1e-300)
                    vl = np.linalg.norm(v_n, axis=1)
                    koh = vl / np.maximum(cnt_n, 1e-300)
                    dir_n = v_n / np.where(vl > 0, vl, 1.0)[:, None]
                    dir_n = np.nan_to_num(dir_n, nan=0.0, posinf=0.0, neginf=0.0)
                    b_n = np.nan_to_num(b_n, nan=0.0, posinf=0.0, neginf=0.0)

                    # ---- A2b: freie Tiefe in Einlassrichtung, Versatz der Grenze ----
                    Rmax = _REG_RADIUS * float(typ)
                    rel = P - P[J[i0]]
                    dJ = dir_n[J]
                    bJ = b_n[J]
                    ds = dJ[i0]
                    bs = bJ[i0]
                    t = np.einsum('ij,ij->i', rel, ds)
                    l2 = np.maximum(d0 ** 2 - t ** 2, 0.0)
                    ahead = (bs > 0) & (t > 0) & (l2 <= (0.75 * bs) ** 2) \
                        & (d0 <= 2.5 * bs + Rmax) & (hk_ >= 1.3 * bs) & np.isfinite(t)
                    tmaxJ = np.zeros(nj)
                    tminJ = np.full(nj, np.inf)
                    if ahead.any():
                        np.maximum.at(tmaxJ, i0[ahead], t[ahead])
                        np.minimum.at(tminJ, i0[ahead], t[ahead])
                    tmax_n = np.where(mk, tmaxJ[ii], 0.0).max(axis=1)
                    tmin_n = np.where(mk, tminJ[ii], np.inf).min(axis=1)
                    hat = np.isfinite(tmin_n) & (tmax_n > 0)
                    delta_n = np.where(hat, np.clip(tmin_n - 0.5 * b_n, 0.0, Rmax), 0.0)
                    Dg = np.where(hat, tmax_n - delta_n, 0.0)

                    # ---- Gewicht je Knoten ----
                    t_n = np.einsum('ij,ij->i', rel, dir_n)
                    l2n = np.maximum(d0 ** 2 - t_n ** 2, 0.0)
                    de = np.sqrt(np.maximum(t_n - delta_n, 0.0) ** 2 + l2n)
                    bsafe = np.maximum(b_n, 1e-300)
                    H = np.maximum(hr_, 1e-300)
                    w_dick = np.clip((H / bsafe - 1.2) / max(_ZONEN_SPRUNG - 1.2, 1e-6), 0.0, 1.0)
                    w_tap = np.clip((_ZONEN_R1 * H - de) / (r_breite * H), 0.0, 1.0)
                    w_geg = np.clip((Dg / bsafe - _ZONEN_GEGEN_0)
                                    / max(_ZONEN_GEGEN_1 - _ZONEN_GEGEN_0, 1e-6), 0.0, 1.0)
                    w_ein = np.clip((G_n - _ZONEN_EIN_0)
                                    / max(_ZONEN_EIN_1 - _ZONEN_EIN_0, 1e-6), 0.0, 1.0)
                    w_koh = np.clip((koh - 0.15) / 0.2, 0.0, 1.0)
                    w_ok = (cnt_n >= _ZONEN_MIN_KANTEN) & (b_n > 0) & (hr_ > 0) \
                        & (vl > 0) & (t_n >= delta_n - b_n)
                    wM_n = w_dick * w_tap * w_geg * w_ein * w_koh * w_ok
                    wM_n = np.clip(np.nan_to_num(wM_n, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)

                    # ---- auf die Elemente ----
                    wn4 = wM_n[T4]
                    idx = np.nonzero((wn4.max(axis=1) > 0) & (w_res > 0))[0]
                    if len(idx):
                        w4 = wn4[idx]
                        dv = (dir_n[T4[idx]] * w4[:, :, None]).sum(axis=1)
                        dl = np.linalg.norm(dv, axis=1)
                        okd = np.isfinite(dl) & (dl > 1e-12)
                        wM = np.where(okd, w4.mean(axis=1) * w_res[idx], 0.0)
                        wM = np.clip(np.nan_to_num(wM, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)
                        dM = dv / np.where(okd, dl, 1.0)[:, None]
                        dM = np.nan_to_num(dM, nan=0.0, posinf=0.0, neginf=0.0)
                        besser = wM > w_e[idx]
                        ib_ = idx[besser]
                        if len(ib_):
                            w_e[ib_] = wM[besser]
                            d_e[ib_] = dM[besser]
    except Exception:
        pass

    w_e = np.clip(np.nan_to_num(w_e, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)
    d_e = np.nan_to_num(d_e, nan=0.0, posinf=0.0, neginf=0.0)
    return w_e, d_e


# ====================== Runde 8: Strang am Anspritzpunkt ======================

def _strang(P, start, vol_node, Vtot, Q, hn_roh, h_node, hr_n, R_roh,
            r_of, c_of, offmask):
    """Runde 8, Baustein A (A1 bis A5), Runde 9: Ei statt Paraboloid.
    Liefert None (kein Strang) oder (wolke [n] bool, t_w [n] Simulationszeit in s,
    V_W Volumen der Wolke in m^3). Alle Längen intern in m."""
    n = len(P)
    start = int(start)
    if R_roh is None or hn_roh is None or hr_n is None:
        return None
    Q = float(Q)
    Vtot = float(Vtot)
    if not (np.isfinite(Q) and Q > 0 and np.isfinite(Vtot) and Vtot > 0):
        return None
    if start < 0 or start >= n:
        return None

    # ---------------- A1: Erkennung ----------------
    hA = float(np.asarray(hn_roh, dtype=float)[start])
    if not np.isfinite(hA) or hA < _STRANG_H_MIN * 1e-3:
        return None
    hr_ = np.asarray(hr_n, dtype=float)
    if hr_.shape != (n,):
        return None
    okr = np.isfinite(hr_) & (hr_ > 0)
    if not okr.any() or not bool(okr[start]):
        return None
    med_r = float(np.median(hr_[okr]))
    if not np.isfinite(med_r) or med_r <= 0:
        return None
    rel = float(hr_[start]) / med_r
    if not np.isfinite(rel) or rel < _STRANG_REL_MIN:
        return None
    relv = P - P[start]
    dist = np.linalg.norm(relv, axis=1)
    okp = np.isfinite(dist)
    # n1: Knoten im Umkreis, der Anspritzknoten selbst zählt mit
    n1 = int(np.sum(okp & (dist <= _STRANG_R_ZAEHL * 1e-3)))
    if n1 < _STRANG_N_MIN:
        return None

    # ---------------- A2: Richtung (wie die Anspritzzone in _zonen) ----------------
    bn = np.asarray(R_roh['bn'])
    nb = np.asarray(R_roh['nb'], dtype=float)
    okn = np.asarray(R_roh['okn'], dtype=bool)
    xb = np.asarray(R_roh['xb'], dtype=float)
    k = int(np.searchsorted(bn, start))
    if not (k < len(bn) and int(bn[k]) == start and bool(okn[k])):
        return None
    hZ = float(np.asarray(h_node, dtype=float)[start])   # Mittelungsradius wie in _zonen
    if not np.isfinite(hZ) or hZ <= 0:
        return None
    d0v = nb[k].copy()
    db = np.linalg.norm(xb - P[start], axis=1)
    nah = (db <= 0.5 * hZ) & okn & ((nb @ d0v) > 0.0)
    dv = nb[nah].sum(axis=0) if nah.any() else d0v
    ln = float(np.linalg.norm(dv))
    dA = dv / ln if (np.isfinite(ln) and ln > 1e-9) else d0v
    if not (np.all(np.isfinite(dA)) and abs(float(np.linalg.norm(dA)) - 1.0) < 1e-6):
        return None

    # ---------------- A3: Länge ----------------
    s = relv @ dA
    rho2 = np.maximum(dist ** 2 - s ** 2, 0.0)
    okp = okp & np.isfinite(s) & np.isfinite(rho2)
    s = np.where(okp, s, -1.0)          # ungültige Knoten liegen außerhalb
    rho2 = np.where(okp, rho2, np.inf)
    achse = okp & (s >= 0.0) & (rho2 < (_STRANG_R_ACHSE * 1e-3) ** 2)
    sa = np.sort(s[achse])
    if len(sa) == 0:
        return None
    luecke = np.nonzero(np.diff(sa) > _STRANG_LUECKE * 1e-3)[0]
    frei = float(sa[int(luecke[0])]) if len(luecke) else float(sa[-1])
    # Runde 9, A1: freie Länge mindestens _STRANG_FREI_MIN mal hA, sonst kein Strang
    if not np.isfinite(frei) or frei < float(_STRANG_FREI_MIN) * hA:
        return None
    L = min(_STRANG_L_MAX * 1e-3, frei)
    if not np.isfinite(L) or L < _STRANG_L_MIN * 1e-3:
        return None

    # ---------------- A4: Form der Wolke (Ei um die Achse, Runde 9) ----------------
    R_ei = max(float(_EI_R) * 1e-3, 1e-9)
    a_ei = max(float(_EI_A) * L, 1e-12)
    with np.errstate(all='ignore'):
        q2 = rho2 / (R_ei * R_ei)                         # (rho / R)^2
        ell = ((s - float(_EI_MITTE) * L) / a_ei) ** 2 + q2
        key = s / L + float(_EI_C) * q2
    ell = np.where(okp & np.isfinite(ell), ell, np.inf)
    key = np.where(okp & np.isfinite(key), key, np.inf)
    wolke = okp & (s >= -_STRANG_S_RUECK * 1e-3) & (ell <= 1.0)
    wolke[start] = True
    # Nur Knoten, die im Netz über Wolkenknoten mit dem Anspritzknoten verbunden sind
    # (keine vorab gefüllten Inseln hinter einer Lücke).
    rr = r_of[offmask]
    cc = c_of[offmask]
    kk = wolke[rr] & wolke[cc]
    Gw = csr_matrix((np.ones(int(kk.sum())), (rr[kk], cc[kk])), shape=(n, n))
    _, lab = connected_components(Gw, directed=False)
    lab = np.asarray(lab).ravel()
    if lab.shape != (n,):
        return None
    wolke = wolke & (lab == lab[start])
    nw = int(wolke.sum())
    if nw < _STRANG_N_WOLKE:
        return None
    vn = np.asarray(vol_node, dtype=float)
    if vn.shape != (n,):
        return None
    vn = np.maximum(np.nan_to_num(vn, nan=0.0, posinf=0.0, neginf=0.0), 0.0)
    V_W = float(vn[wolke].sum())
    if not np.isfinite(V_W) or V_W <= 0 or V_W > _STRANG_V_MAX * Vtot:
        return None

    # ---------------- A5: Zeiten (Runde 9) ----------------
    # Reihenfolge nach key = s/L + _EI_C * (rho/R)^2 (erst der Kern entlang der Achse,
    # dann die Hülle). Zeit = aufsummiertes Knotenvolumen in dieser Reihenfolge / Q.
    # Der letzte Knoten hat damit genau V_W / Q.
    t_end = V_W / Q
    if not np.isfinite(t_end) or t_end <= 0:
        return None
    idw = np.nonzero(wolke)[0]
    kw_ = key[idw]
    kw_ = np.where(np.isfinite(kw_), kw_, np.inf)
    reihe = idw[np.argsort(kw_, kind='stable')]
    t_w = np.zeros(n)
    t_w[reihe] = np.cumsum(vn[reihe]) / Q
    t_w[start] = 0.0
    t_w = np.clip(np.nan_to_num(t_w, nan=t_end, posinf=t_end, neginf=0.0), 0.0, t_end)
    return wolke, t_w, V_W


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

    # Iteration 4: Länge für das Lagenmaß aus der kleinsten Höhe des Tetraeders
    # (Höhe über der Fläche i = 1 / |Gradient der Formfunktion i|)
    a_lage = None
    if _LAGEN_HOEHE:
        try:
            gmax_l = np.sqrt(np.einsum('mik,mik->mi', G, G)).max(axis=1)
            okl_ = gut & np.isfinite(gmax_l) & (gmax_l > 0)
            al_ = np.where(okl_, 1.0 / (0.8165 * np.where(okl_, gmax_l, 1.0)), 0.0)
            if al_.shape == (M,) and np.all(np.isfinite(al_)):
                a_lage = al_
        except Exception:
            a_lage = None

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

    # Runde 7, Baustein A: Zusatzterm der Zonenelemente (None = keine Zone)
    zid = None      # Nummern der Zonenelemente
    zinv = None     # ihre Positionen im Matrixmuster, Form (nz*16,)
    zdL = None      # (1 - beta_e) * (L_richtung - L_isotrop), Form (nz, 16)
    # Iteration 2: Zusatzterm der Elemente im freien Strang (None = keiner), je Schritt neu
    sid = None
    sinv = None
    sdL = None

    def assemble(kel, zone=False):
        data = np.bincount(inv, weights=(Lflat * kel[:, None]).ravel(), minlength=nnz)
        if zone and zid is not None:
            # Tensor kel * (beta*I + (1-beta) d d^T) in den Zonenelementen
            data = data + np.bincount(zinv, weights=(zdL * kel[zid][:, None]).ravel(),
                                      minlength=nnz)
        if zone and sid is not None:
            # Iteration 2: freier Strang, Tensor kel * (beta*I + (1-beta) d d^T), gewichtet
            data = data + np.bincount(sinv, weights=(sdL * kel[sid][:, None]).ravel(),
                                      minlength=nnz)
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
    R_roh = None   # Runde 7: Zwischenwerte der Kugelsuche (Randknoten, Normalen)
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
            # wie _dicke_knoten(P, T4), die Zwischenwerte werden für Runde 7 behalten
            R_roh = _dicke_roh(P, T4)
            hn_roh = None if R_roh is None else R_roh['hn']
            if hn_roh is not None:
                hn_roh = np.asarray(hn_roh, dtype=float)
                if hn_roh.shape != (n,):
                    hn_roh = None
        except Exception:
            hn_roh = None
            R_roh = None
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
                                            w_e_form, glatt, n, a_lage=a_lage)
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

    # ---------- Runde 7: regionale Dicke (für Baustein A und B, Runde 8: Strang) ----------
    hr_n = None
    typ_h = 0.0
    if _ZONEN or _STUFEN or _STRANG:
        try:
            if hn_roh is not None and np.all(np.isfinite(hn_roh)):
                rg = _dicke_regional(P, hn_roh)
                if rg is not None:
                    hrv = np.asarray(rg[0], dtype=float)
                    tv_ = float(rg[1])
                    if hrv.shape == (n,) and np.all(np.isfinite(hrv)) \
                            and np.all(hrv > 0) and np.isfinite(tv_) and tv_ > 0:
                        hr_n = hrv
                        typ_h = tv_
        except Exception:
            hr_n = None
            typ_h = 0.0

    # ---------- Runde 7, Baustein B: Stufen nach relativer Dicke ----------
    # stufen_e = None ergibt genau Runde 6.1.
    stufen_e = None
    if _STUFEN and hr_n is not None:
        try:
            se = np.asarray(_stufen_faktor(T4, hn_roh, hr_n), dtype=float)
            if se.shape == (M,):
                se = np.where(np.isfinite(se) & (se > 0), se, 1.0)
                stufen_e = np.clip(se, 0.5, 1.5)
        except Exception:
            stufen_e = None

    # ---------- Runde 8, Baustein A: Strang am Anspritzpunkt ----------
    # strang = None ergibt genau Runde 7 (mit Anspritzzone).
    # strang = (Maske der Wolke [n], Simulationszeit je Knoten [n], Volumen der Wolke)
    strang = None
    if _STRANG:
        try:
            if hr_n is not None and R_roh is not None and hn_roh is not None:
                sg_ = _strang(P, start, vol_node, Vtot, Q, hn_roh, h_node, hr_n,
                              R_roh, r_of, c_of, offmask)
                if sg_ is not None:
                    wm_ = np.asarray(sg_[0], dtype=bool)
                    tw_ = np.asarray(sg_[1], dtype=float)
                    vw_ = float(sg_[2])
                    te_ = vw_ / Q
                    if wm_.shape == (n,) and tw_.shape == (n,) and bool(wm_[start]) \
                            and int(wm_.sum()) >= _STRANG_N_WOLKE \
                            and np.isfinite(vw_) and vw_ > 0 \
                            and vw_ <= _STRANG_V_MAX * Vtot \
                            and np.isfinite(te_) and te_ > 0 \
                            and np.all(np.isfinite(tw_[wm_])):
                        tw_ = np.clip(np.nan_to_num(tw_, nan=te_, posinf=te_, neginf=0.0),
                                      0.0, te_)
                        strang = (wm_, tw_, vw_)
        except Exception:
            strang = None

    # ---------- Runde 7, Baustein A: Eintrittszonen ----------
    # zid = None und w_zone_n = 0 ergeben genau Runde 6.1.
    # Runde 8, A6: mit erkanntem Strang entfällt die Anspritzzone, Mündungszonen bleiben.
    zone_aktiv = False
    w_zone_n = np.zeros(n)
    if _ZONEN and hr_n is not None:
        form_alt = form_e
        try:
            wz, dz = _zonen(P, T4, vol, start, h_e, h_node, hn_roh, hr_n, typ_h,
                            R_roh, r_of, c_of, offmask,
                            mit_anspritz=(strang is None), a_lage=a_lage)
            wz = np.asarray(wz, dtype=float)
            dz = np.asarray(dz, dtype=float)
            if wz.shape == (M,) and dz.shape == (M, 3):
                wz = np.clip(np.nan_to_num(wz, nan=0.0, posinf=0.0, neginf=0.0), 0.0, 1.0)
                dz = np.nan_to_num(dz, nan=0.0, posinf=0.0, neginf=0.0)
                dn_ = np.linalg.norm(dz, axis=1)
                okz = (wz > 1e-6) & (dn_ > 0.5) & (dn_ < 1.5) & gut
                idz = np.nonzero(okz)[0]
                if len(idz):
                    beta0 = float(np.clip(_ZONEN_BETA, 0.02, 1.0))
                    dzz = dz[idz] / dn_[idz][:, None]
                    gd = np.einsum('mik,mk->mi', G[idz], dzz)             # (nz, 4)
                    Ld = (gd[:, :, None] * gd[:, None, :]
                          * vol[idz][:, None, None]).reshape(len(idz), 16)
                    fak_z = (wz[idz] * (1.0 - beta0))[:, None]
                    zdL_neu = fak_z * (Ld - Lflat[idz])
                    zinv_neu = inv.reshape(M, 16)[idz].ravel()
                    if np.all(np.isfinite(zdL_neu)) and zdL_neu.shape == (len(idz), 16) \
                            and zinv_neu.shape == (len(idz) * 16,):
                        wz_eff = np.zeros(M)
                        wz_eff[idz] = wz[idz]
                        wzn = np.bincount(T4.ravel(), weights=np.repeat(vol * wz_eff, 4),
                                          minlength=n) / wv_safe
                        wzn = np.clip(np.nan_to_num(wzn, nan=0.0, posinf=0.0, neginf=0.0),
                                      0.0, 1.0)
                        # A4: in der Zone ersetzt die Überbrückung den psi-Formfaktor
                        form_neu = 1.0 + (1.0 - wz_eff) * (form_alt - 1.0)
                        form_neu = np.where(np.isfinite(form_neu) & (form_neu > 0),
                                            form_neu, 1.0)
                        form_neu = np.clip(form_neu, _F_MIN, 1.6)
                        zid = idz
                        zinv = zinv_neu
                        zdL = zdL_neu
                        w_zone_n = wzn
                        form_e = form_neu
                        zone_aktiv = True
        except Exception:
            zid = None
            zinv = None
            zdL = None
            zone_aktiv = False
            w_zone_n = np.zeros(n)
            form_e = form_alt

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

    # ---------- Iteration 1: Tabelle für die abgekühlte Wandschicht ----------
    # wand_tab = None ergibt den Rechenweg von Runde 9.
    wand_tab = None
    ftau_e = np.ones(M)      # Lastanteil der Hauptwände (für die Wandschubspannung)
    if _WANDSCHICHT:
        try:
            wand_tab = _wandschicht_tabelle()
            if not np.all(np.isfinite(wand_tab[0])):
                wand_tab = None
            c1_ = np.clip(np.nan_to_num(corr, nan=1.0, posinf=1.0, neginf=0.2), 0.2, 1.0)
            ftau_e = np.clip(0.63 / (1.63 - c1_), 0.2, 1.0)
        except Exception:
            wand_tab = None
            ftau_e = np.ones(M)
    tauw_e = np.zeros(M)     # Wandschubspannung je Element (aus dem letzten Druckfeld)

    # ---------- Runde 8, Baustein B: Faktor auf die Randschicht ----------
    # schicht_fak = 1.0 ergibt genau Runde 7.
    schicht_fak = 1.0
    if _SCHICHT_LANG:
        try:
            sp_ = max(float(_SCHICHT_T1) - float(_SCHICHT_T0), 1e-9)
            an_ = min(max((t_v - float(_SCHICHT_T0)) / sp_, 0.0), 1.0)
            sf_ = 1.0 + (float(_SCHICHT_FAK) - 1.0) * an_
            if np.isfinite(sf_) and sf_ > 0:
                schicht_fak = float(sf_)
        except Exception:
            schicht_fak = 1.0

    # ---------- Füllsimulation ----------
    filled = np.zeros(n, dtype=bool)
    f = np.zeros(n)
    t_fill = np.full(n, np.inf)
    filled[start] = True
    f[start] = 1.0
    t_fill[start] = 0.0
    inj_vol = float(vol_node[start])
    # Runde 8, A5: die Wolke ist vor der Simulation gefüllt
    if strang is not None:
        wm_, tw_, vw_ = strang
        filled[wm_] = True
        f[wm_] = 1.0
        t_fill[wm_] = tw_[wm_]
        t_fill[start] = 0.0
        inj_vol = float(vw_)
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

    # ---------- Iteration 2: freier Strang, Vorbereitung ----------
    # strom_ok = False ergibt den Rechenweg von Iteration 1.
    strom_ok = False
    if _STROM:
        try:
            a_el_s = _lagen_laenge(np.maximum(vol, 0.0), a_lage)
            N_el_s = np.where(a_el_s > 0, h_e / np.where(a_el_s > 0, a_el_s, 1.0), 0.0)
            # nur wo das Netz die Dicke auflöst (Lagenmaß wie in Runde 6)
            w_res_s = np.clip((N_el_s - _LAGEN_0) / (_LAGEN_1 - _LAGEN_0), 0.0, 1.0)
            w_res_s = np.where(gut, np.nan_to_num(w_res_s, nan=0.0, posinf=0.0, neginf=0.0), 0.0)
            if np.any(w_res_s > 0):
                rr_s = r_of[offmask]
                cc_s = c_of[offmask]
                el_s = np.linalg.norm(P[rr_s] - P[cc_s], axis=1)
                A_s = csr_matrix((np.ones(len(rr_s)), (rr_s, cc_s)), shape=(n, n))
                W_s = csr_matrix((el_s, (rr_s, cc_s)), shape=(n, n))
                b_n = h_node.copy()          # Strombreite je Knoten
                d_n = np.zeros((n, 3))       # Richtung je Knoten
                fr_n = np.zeros(n)           # Strang-Gewicht je Knoten (0 = geführte Strömung)
                invM_s = inv.reshape(M, 16)
                # in den festen Eintrittszonen (Runde 7) wirkt deren Tensor
                wz_e_s = np.clip(np.nan_to_num(w_zone_n[T4].mean(axis=1)), 0.0, 1.0)
                beta_s = float(np.clip(_STROM_BETA, 0.02, 1.0))
                Ff_s = np.zeros(n)           # gefüllter Anteil der Umgebung je Knoten
                fade_ok = bool(_STROM_FADE) and (glatt is not None)
                # Hohlraum des Anspritzpunkts: R_g = größte Wanddicke der Knoten, deren
                # Dickenkugel bis zum Anspritzpunkt reicht
                dist_g_s = np.linalg.norm(P - P[start], axis=1)
                inn_s = dist_g_s <= h_node
                R_g_s = float(h_node[inn_s].max()) if inn_s.any() else float(h_node[start])
                R_g_s = max(R_g_s, 1e-9)
                wg_n = np.clip((dist_g_s - float(_STROM_ANSPRITZ_0) * R_g_s)
                               / (max(float(_STROM_ANSPRITZ_1) - float(_STROM_ANSPRITZ_0), 1e-6)
                                  * R_g_s), 0.0, 1.0)
                wg_n = np.nan_to_num(wg_n, nan=0.0, posinf=1.0, neginf=0.0)
                # Iteration 3: Eintrittsverlust hinter Erweiterungen, Vorbereitung
                exp_ok_s = False
                if _EXPANSION:
                    try:
                        hA_g_s = float(h_node[start])
                        tiefe_g_s = hA_g_s
                        ag_s = _anspritz_geometrie(P, start, h_node, R_roh)
                        if ag_s is not None:
                            tiefe_g_s = float(ag_s[2])
                        # Blase am Anspritzpunkt: Abstand kleiner als die lokale Wanddicke,
                        # begrenzt durch die freie Tiefe; dort gilt bx = h
                        hz_g_s = np.maximum(hA_g_s, np.minimum(h_node, tiefe_g_s))
                        wgx_n = np.clip((dist_g_s - _ZONEN_R0 * hz_g_s)
                                        / (max(_ZONEN_R1 - _ZONEN_R0, 1e-6) * hz_g_s), 0.0, 1.0)
                        wgx_n = np.nan_to_num(wgx_n, nan=0.0, posinf=1.0, neginf=0.0)
                        bx_n = h_node.copy()     # Strombreite für den Eintrittsverlust
                        exp_ok_s = True
                    except Exception:
                        exp_ok_s = False
                strom_ok = True
        except Exception:
            strom_ok = False

    # ---------- Iteration 4: Stufen nur hinter einer Verengung, Vorbereitung ----------
    # stv_ok = False ergibt die Regel von Runde 9.
    stv_ok = False
    if _STUFEN_STROMAUF and _STUFEN_NEU and stufen_e is not None and hr_n is not None:
        try:
            if np.any(stufen_e < 1.0):
                rr_v = r_of[offmask]
                cc_v = c_of[offmask]
                A_v = csr_matrix((np.ones(len(rr_v)), (rr_v, cc_v)), shape=(n, n))
                hr_v = np.asarray(hr_n, dtype=float)
                m_v = hr_v.copy()        # größte regionale Dicke stromauf, je Knoten
                stv_ok = True
        except Exception:
            stv_ok = False

    # ---------- Iteration 5: Quellströmung in der Masse am Anspritzpunkt, Vorbereitung ----------
    # entw_e = None ergibt den Rechenweg von Iteration 4.
    entw_e = None
    entw_v = 1.0
    if _ENTWICKLUNG:
        try:
            if strom_ok and exp_ok_s and R_roh is not None and ag_s is not None:
                entw_v = float(_masse_verhaeltnis(P, start, h_node, ag_s[0], ag_s[1], ag_s[2]))
                w_m = float(np.clip((entw_v - float(_ENTW_V0))
                                    / max(float(_ENTW_V1) - float(_ENTW_V0), 1e-6), 0.0, 1.0))
                dall_m = np.asarray(R_roh['d_all'], dtype=float)
                if np.isfinite(w_m) and w_m > 0.0 and dall_m.shape == (n,):
                    dall_m = np.maximum(np.nan_to_num(dall_m, nan=0.0, posinf=0.0, neginf=0.0), 0.0)
                    d2_m = (dall_m[T4] ** 2).mean(axis=1)
                    wb_m = np.clip((float(_ENTW_R1) * hz_g_s - dist_g_s)
                                   / (max(float(_ENTW_R1) - float(_ENTW_R0), 1e-6) * hz_g_s),
                                   0.0, 1.0) * w_m
                    wb_m = np.nan_to_num(wb_m, nan=0.0, posinf=0.0, neginf=0.0)
                    wbe_m = np.clip(wb_m[T4].mean(axis=1), 0.0, 1.0)
                    if _ENTW_AUFLOESUNG:
                        wbe_m = wbe_m * w_res_s
                    if d2_m.shape == (M,) and wbe_m.shape == (M,) and np.all(np.isfinite(d2_m)) \
                            and np.all(np.isfinite(wbe_m)) and np.any(wbe_m > 0):
                        entw_e = (d2_m, wbe_m)
        except Exception:
            entw_e = None

    UNITS = _BUDGET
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
        # Runde 8, Baustein B: stärkere Randschicht bei langer Füllzeit
        if schicht_fak != 1.0:
            delta = delta * schicht_fak
        hf = np.maximum(h_e - 2.0 * delta, 0.1 * h_e)
        # Iteration 1: abgekühlte Wandschicht statt erstarrter Schicht
        wand_f = None
        if wand_tab is not None:
            try:
                s_lev = _LEV * np.cbrt(_ALPHA * a_e * h_e)
                t_lev = s_lev ** 2 / (math.pi * _ALPHA)
                t_eff = np.minimum(age, t_lev)
                wfk = _wandschicht_faktor(wand_tab, t_eff, h_e, tauw_e)
                if wfk.shape == (M,) and np.all(np.isfinite(wfk)):
                    wand_f = np.clip(wfk, 0.02, 1.0)
            except Exception:
                wand_f = None
        if wand_f is not None:
            hf = h_e
        # Runde 6, Ä1: Formfaktor (form_e = 1 ergibt Runde 5.1)
        kel = hf ** 3 / (12.0 * eta_e * h_e) * corr * form_e
        # Iteration 5: Quellströmung in der Masse am Anspritzpunkt, kel = min(kel, c d^2 / eta)
        if entw_e is not None:
            try:
                kdev_m = float(_ENTW_C) * entw_e[0] / eta_e
                fdev_m = np.clip(kdev_m / np.maximum(kel, 1e-300), float(_ENTW_MIN), 1.0)
                fdev_m = np.nan_to_num(fdev_m, nan=1.0, posinf=1.0, neginf=1.0)
                kel_m = kel * (1.0 - entw_e[1] * (1.0 - fdev_m))
                if kel_m.shape == (M,) and np.all(np.isfinite(kel_m)) and np.all(kel_m > 0):
                    kel = kel_m
            except Exception:
                pass
        if wand_f is not None:
            kel = kel * wand_f
        # Runde 7, Baustein B: Stufen nach relativer Dicke
        if stufen_e is not None:
            st_e = stufen_e
            if stv_ok:
                # Iteration 4: Faktor aus der relativen Dicke gegenüber stromauf, der
                # schwächere der beiden Faktoren gilt
                try:
                    g4_v = filled[T4]
                    c4_v = g4_v.sum(axis=1)
                    rel_v = hr_v / np.maximum(m_v, 1e-12)
                    fd_n = np.where(rel_v < _STUFEN_G1, float(_STUFEN_DUENN),
                                    np.where(rel_v < _STUFEN_G2, float(_STUFEN_MITTEL), 1.0))
                    fd_e = np.where(c4_v > 0, (fd_n[T4] * g4_v).sum(axis=1) / np.maximum(c4_v, 1),
                                    stufen_e)
                    fd_e = np.clip(np.nan_to_num(fd_e, nan=1.0, posinf=1.0, neginf=1.0), 0.5, 1.0)
                    st_v = np.maximum(stufen_e, np.minimum(fd_e, 1.0))
                    if st_v.shape == (M,) and np.all(np.isfinite(st_v)):
                        st_e = np.where(stufen_e < 1.0, st_v, stufen_e)
                except Exception:
                    st_e = stufen_e
            kel = kel * st_e
        # Runde 7, Baustein A: Zonenelemente mit richtungsabhängiger Leitfähigkeit
        # Iteration 2: Elemente im freien Strang (Tensor je Schritt neu)
        if strom_ok:
            try:
                sid = None
                g4_s = filled[T4]
                c4_s = g4_s.sum(axis=1)
                frei_s = np.ones(n)
                if fade_ok:
                    # gefüllter Anteil der Umgebung: Glättung über etwa 0.75 h (Operator von corr)
                    A2_s, Wn_s, m2_s, di2_s = glatt
                    Ff_s, itf_s = _pcg(A2_s, Wn_s * filled * m2_s, Ff_s * m2_s, m2_s, di2_s,
                                       1e-3, 200)
                    Ff_s = np.clip(np.nan_to_num(Ff_s, nan=1.0, posinf=1.0, neginf=0.0), 0.0, 1.0)
                    frei_s = np.clip((1.0 - Ff_s - float(_STROM_FADE_0))
                                     / max(float(_STROM_FADE_1) - float(_STROM_FADE_0), 1e-6),
                                     0.0, 1.0)
                    units += float(itf_s) * per_iter
                fe_s = (fr_n[T4] * frei_s[T4] * g4_s).sum(axis=1) / np.maximum(c4_s, 1)
                ae_s = fe_s * w_res_s * (1.0 - wz_e_s)
                ida_s = np.nonzero(ae_s > 1e-3)[0]
                if len(ida_s):
                    dv_s = (d_n[T4[ida_s]] * g4_s[ida_s][:, :, None]).sum(axis=1)
                    dl_s = np.linalg.norm(dv_s, axis=1)
                    okd_s = np.isfinite(dl_s) & (dl_s > 1e-9)
                    koh_s = np.clip(dl_s / np.maximum(c4_s[ida_s], 1), 0.0, 1.0)
                    de_s = dv_s / np.where(okd_s, dl_s, 1.0)[:, None]
                    aa_s = np.where(okd_s, ae_s[ida_s] * koh_s, 0.0)
                    gd_s = np.einsum('mik,mk->mi', G[ida_s], de_s)
                    Ld_s = (gd_s[:, :, None] * gd_s[:, None, :]
                            * vol[ida_s][:, None, None]).reshape(len(ida_s), 16)
                    sdL_neu = (aa_s * (1.0 - beta_s))[:, None] * (Ld_s - Lflat[ida_s])
                    if np.all(np.isfinite(sdL_neu)):
                        sdL = sdL_neu
                        sinv = invM_s[ida_s].ravel()
                        sid = ida_s
            except Exception:
                sid = None
        # Iteration 3: Eintrittsverlust hinter Erweiterungen, Faktor (bx/h)^3 auf die
        # Leitfähigkeit; nicht im freien Strang und nicht in den Eintrittszonen
        if strom_ok and exp_ok_s:
            try:
                g4_x = filled[T4]
                c4_x = g4_x.sum(axis=1)
                rx_n = np.clip(bx_n / h_node, float(_EXP_MIN), 1.0)
                fx_e = np.where(c4_x > 0, (rx_n[T4] * g4_x).sum(axis=1) / np.maximum(c4_x, 1), 1.0)
                fx_e = np.clip(np.nan_to_num(fx_e, nan=1.0, posinf=1.0, neginf=1.0),
                               float(_EXP_MIN), 1.0)
                wx_e = 1.0 - wz_e_s
                if sid is not None:
                    wx_e = wx_e * (1.0 - np.clip(ae_s, 0.0, 1.0))
                kx_e = 1.0 - wx_e * (1.0 - fx_e ** float(_EXP_POT))
                if kx_e.shape == (M,) and np.all(np.isfinite(kx_e)):
                    kel = kel * np.clip(kx_e, 0.0, 1.0)
            except Exception:
                pass
        K, C, dg, cdata = assemble(kel, True)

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
        # Iteration 1: Wandschubspannung für die Wandschicht-Tabelle (gedämpft)
        if wand_tab is not None:
            try:
                tw_neu = 0.5 * ftau_e * h_e * gn
                tw_neu = np.where(np.isfinite(tw_neu) & (tw_neu > 0), tw_neu, tauw_e)
                tauw_e = np.where(touched,
                                  np.where(tauw_e > 0,
                                           np.sqrt(np.maximum(tauw_e * tw_neu, 0.0)), tw_neu),
                                  tauw_e)
            except Exception:
                pass

        # Temperatur: Abkühlung an der Wand und Scherwärme
        cond = 4.0 * np.sqrt(_ALPHA * age_n / math.pi)
        htc = 2.0 * _HC * age_n / _RHOCP
        dfc = np.minimum(cond, htc) / h_node
        cool = (_TM - _TW) * np.minimum(0.5 * dfc, 0.4)
        if wand_tab is not None and _WAND_OHNE_KUEHL:
            cool = cool * 0.0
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

        f_prev_s = filled.copy()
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

        # Iteration 2: Strombreite und Richtung der neu gefüllten Knoten
        if strom_ok:
            try:
                neu_s = filled & (~f_prev_s)
                if neu_s.any():
                    # Fließrichtung zum neuen Knoten aus dem Druckfeld dieses Schritts
                    sel_s = np.nonzero(neu_s[T4].any(axis=1) & touched)[0]
                    wk_s = vol[sel_s] * kel[sel_s]
                    vd_s = np.zeros((n, 3))
                    for k_s in range(3):
                        vd_s[:, k_s] = -np.bincount(T4[sel_s].ravel(),
                                                    weights=np.repeat(wk_s * gp[sel_s, k_s], 4),
                                                    minlength=n)
                    vd_s = np.nan_to_num(vd_s, nan=0.0, posinf=0.0, neginf=0.0)
                    vl_s = np.linalg.norm(vd_s, axis=1)
                    vh_s = vd_s / np.where(vl_s > 0, vl_s, 1.0)[:, None]
                    ass_s = f_prev_s.copy()
                    todo_s = neu_s.copy()
                    for _ in range(4):
                        if not todo_s.any():
                            break
                        af_s = ass_s.astype(float)
                        cnt_s = A_s @ af_s
                        io_s = np.nonzero(todo_s & (cnt_s > 0))[0]
                        if len(io_s) == 0:
                            break
                        sb_s = (A_s @ (af_s * b_n))[io_s]
                        sw_s = (W_s @ af_s)[io_s]
                        sdd_s = (A_s @ (d_n * af_s[:, None]))[io_s]
                        hi_s = h_node[io_s]
                        wgi_s = wg_n[io_s]
                        # Strombreite: Mittel der schon gefüllten Nachbarn plus Zuwachs,
                        # höchstens die lokale Wanddicke; im Anspritz-Hohlraum die Wanddicke
                        bi_s = np.minimum(hi_s, wgi_s * (sb_s + _STROM_C * sw_s) / cnt_s[io_s]
                                          + (1.0 - wgi_s) * hi_s)
                        fi_s = np.clip((hi_s / np.maximum(bi_s, 1e-12) - _STROM_F0)
                                       / max(_STROM_F1 - _STROM_F0, 1e-6), 0.0, 1.0) * wgi_s
                        # Richtung: im freien Strang von stromauf übernommen, sonst Fließrichtung
                        sl_s = np.linalg.norm(sdd_s, axis=1)
                        dm_s = sdd_s / np.where(sl_s > 0, sl_s, 1.0)[:, None]
                        dn_s = (1.0 - fi_s)[:, None] * vh_s[io_s] + fi_s[:, None] * dm_s
                        dq_s = np.linalg.norm(dn_s, axis=1)
                        okq_s = np.isfinite(dq_s) & (dq_s > 1e-9)
                        dn_s = np.where(okq_s[:, None], dn_s / np.where(okq_s, dq_s, 1.0)[:, None],
                                        vh_s[io_s])
                        b_n[io_s] = bi_s
                        if exp_ok_s:
                            # Iteration 3: Strombreite für den Eintrittsverlust, Zuwachs
                            # _EXP_C mal Vorrücken in Fließrichtung gegenüber den Nachbarn
                            sbx_s = (A_s @ (af_s * bx_n))[io_s] / cnt_s[io_s]
                            xm_s = (A_s @ (P * af_s[:, None]))[io_s] / cnt_s[io_s][:, None]
                            adv_s = np.einsum('ij,ij->i', P[io_s] - xm_s, vh_s[io_s])
                            adv_s = np.where(vl_s[io_s] > 0, np.maximum(adv_s, 0.0),
                                             sw_s / cnt_s[io_s])
                            adv_s = np.nan_to_num(adv_s, nan=0.0, posinf=0.0, neginf=0.0)
                            wxi_s = wgx_n[io_s]
                            bx_n[io_s] = np.minimum(hi_s, wxi_s * (sbx_s + _EXP_C * adv_s)
                                                    + (1.0 - wxi_s) * hi_s)
                        fr_n[io_s] = np.nan_to_num(fi_s, nan=0.0, posinf=0.0, neginf=0.0)
                        d_n[io_s] = np.nan_to_num(dn_s, nan=0.0, posinf=0.0, neginf=0.0)
                        ass_s[io_s] = True
                        todo_s[io_s] = False
                    if todo_s.any():
                        it_s = np.nonzero(todo_s)[0]
                        b_n[it_s] = h_node[it_s]
                        if exp_ok_s:
                            bx_n[it_s] = h_node[it_s]
                        fr_n[it_s] = 0.0
                        d_n[it_s] = vh_s[it_s]
            except Exception:
                pass

        # Iteration 4: größte regionale Dicke stromauf für die neu gefüllten Knoten
        if stv_ok:
            try:
                todo_v = filled & (~f_prev_s)
                ass_v = f_prev_s.copy()
                for _ in range(4):
                    if not todo_v.any():
                        break
                    af_v = ass_v.astype(float)
                    cnt_v = A_v @ af_v
                    io_v = np.nonzero(todo_v & (cnt_v > 0))[0]
                    if len(io_v) == 0:
                        break
                    mu_v = (A_v @ (af_v * m_v))[io_v] / cnt_v[io_v]
                    mn_v = np.maximum(hr_v[io_v], mu_v)
                    m_v[io_v] = np.where(np.isfinite(mn_v), mn_v, hr_v[io_v])
                    ass_v[io_v] = True
                    todo_v[io_v] = False
            except Exception:
                pass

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
                            # Runde 7, A4: in der Zone wirkt Ä1 nicht mehr
                            if zone_aktiv:
                                wf_ = w_form_n * (1.0 - w_zone_n)
                            else:
                                wf_ = w_form_n
                            fq = 1.0 - _FORM_QUELL * wf_
                            fq = np.clip(np.nan_to_num(fq, nan=1.0, posinf=1.0,
                                                       neginf=0.0), 0.0, 1.0)
                            if fq.shape == dts.shape:
                                dts = dts * fq
                        except Exception:
                            pass
                    # ---- Runde 7, A4: Korrektur in der Zone zurücknehmen ----
                    # In der Zone erzeugt die Überbrückung "Kern zuerst, Rand danach".
                    if zone_aktiv:
                        try:
                            fz_ = 1.0 - _ZONEN_QUELL * w_zone_n
                            fz_ = np.clip(np.nan_to_num(fz_, nan=1.0, posinf=1.0,
                                                        neginf=0.0), 0.0, 1.0)
                            if fz_.shape == dts.shape:
                                dts = dts * fz_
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
    ff = None
    if _ERSTARRT_HTC:
        # Iteration 1: erstarrte Tiefe mit Wärmeübergang, ohne den Faktor 0.6
        try:
            dl = np.asarray(_erstarrte_tiefe(age), dtype=float)
            if dl.shape == (n,) and np.all(np.isfinite(dl)):
                fz = np.minimum(1.0, 2.0 * np.maximum(dl, 0.0) / np.maximum(h_node, 1e-6))
                ff_neu = 100.0 * float(np.sum(vol_node * fz)) / Vtot
                if np.isfinite(ff_neu) and ff_neu >= 0.0:
                    ff = ff_neu
        except Exception:
            ff = None
    if ff is None:
        # Regel bis Runde 9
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
