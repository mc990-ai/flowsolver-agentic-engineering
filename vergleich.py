import numpy as np

def vergleiche(t_solver, t_ref, punkte, anspritz, schwelle=0.10, nah_anteil=0.10, stufen=(0.25, 0.50, 0.75)):
    """Vergleicht zwei Füllzeit-Felder auf denselben Knoten.
    t_solver, t_ref: Füllzeit je Knoten in s (t_ref = Moldflow)
    punkte: Knotenkoordinaten (N, 3), anspritz: Anspritzpunkt (3,)
    """
    t_solver = np.asarray(t_solver, float)
    t_ref = np.asarray(t_ref, float)
    t_ges = t_ref.max()                                   # tatsächliche Gesamtfüllzeit laut Moldflow

    fehler = (t_solver - t_ref) / t_ges                   # Anteil der Gesamtfüllzeit, + = Solver zu spät
    betrag = np.abs(fehler)

    abstand = np.linalg.norm(punkte - anspritz, axis=1)
    nah = abstand <= nah_anteil * abstand.max()           # innerste 10 % des Abstands zum Anspritzpunkt

    erg = {
        "mittel_abw": betrag.mean(),                      # mittlere Abweichung (Beträge)
        "anteil_unter": (betrag <= schwelle).mean(),      # Anteil Knoten mit höchstens 10 % Abweichung
        "richtung": fehler.mean(),                        # mit Vorzeichen: + zu spät, - zu früh
        "mittel_abw_nah": betrag[nah].mean(),
        "mittel_abw_fern": betrag[~nah].mean(),
    }
    for s in stufen:                                      # simulierte Füllstudie
        gef_ref = t_ref <= s * t_ges                      # von Moldflow gefüllt
        gef_sol = t_solver <= s * t_ges                   # vom Solver gefüllt
        B = (gef_ref & gef_sol).sum()                     # beide
        S = (gef_sol & ~gef_ref).sum()                    # nur Solver
        M = (gef_ref & ~gef_sol).sum()                    # nur Moldflow
        p = int(s * 100)
        erg[f"front_{p}"] = B / (B + S + M)               # Überdeckung
        erg[f"voraus_{p}"] = S / (B + M)                  # nur Solver ÷ alle von Moldflow gefüllten
        erg[f"hinterher_{p}"] = M / (B + M)               # nur Moldflow ÷ alle von Moldflow gefüllten
        erg[f"netto_{p}"] = (S - M) / (B + M)             # = Voraus − Hinterher
    return erg
