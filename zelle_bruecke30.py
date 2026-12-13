# =====================================================================================================
# BRÜCKENTEST: RUNDE 10 UNVERÄNDERT AUF 30 TEILEN DES GROSSEN AUGSBURGER DATENSATZES (Zenodo v5)
# Frage: Sind die neuen Teile für die Füllzeit vergleichbar mit deinen 196? Wenn Runde 10 hier ähnlich
# abschneidet wie auf deinem alten Test (1.96 %), ja. Die 30 Teile sind danach verbraucht und gehören
# nicht zum späteren Test.
#
# Vor jeder Rechnung festgelegt und in plan_v5.json gespeichert:
#   - zugelassen: Material Factor PP GF 30, Masse 543.15 K, Werkzeug 318.15 K, Umschaltpunkt >= 98.5 %
#   - Reihenfolge: alle zugelassenen Teile mit festem Startwert gemischt
#   - Ausschluss wie bei den 196: tatsächliche / vorgegebene Füllzeit > 1.2
#   - die ersten 30 Teile der Reihenfolge, die die Regel bestehen = Brücke (diese Zelle)
#   - die nächsten 200, die sie bestehen = späterer Test (wird hier NICHT geladen)
# Gespeichert je Teil: Kennzahlen und Füllzeit je Knoten. Eine Zelle, frischer Kernel genügt.
# Bricht der Lauf ab: Zelle neu starten, fertige Teile werden übersprungen.
# =====================================================================================================
import os, io, re, sys, glob, json, time, shutil, hashlib, tempfile, threading, zipfile, subprocess, importlib
import urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
try:
    import meshio
except ImportError:
    raise RuntimeError("meshio fehlt. Einmal in einer eigenen Zelle ausführen: %pip install meshio")

# ---------- Einstellungen ----------
URL = "https://zenodo.org/records/18598121/files/data.zip?download=1"
STARTWERT = 20261201
N_BRUECKE, N_TEST = 30, 200
UMSCHALT_MIN = 98.5
ZEIT_TEIL = 7200                   # Sekunden je Teil, nur Schutz gegen Hänger
PARALLEL_LADEN, PARALLEL_RECHNEN = 3, 4
SOLVER_DATEI = os.path.join("autoresearch_runde10", "solver_bestes.py")
SUMME_CHAT = "d0ea2b1c84d4470a190f360055fb4aa6feed26aa26c57462329774ee6572ae4a"
ZIEL_NEU = "spritzguss_daten_neu"
ORDNER = "bruecke_v5"
KNOTEN = os.path.join(ORDNER, "knoten")
os.makedirs(KNOTEN, exist_ok=True)
os.makedirs(ZIEL_NEU, exist_ok=True)

# ---------- 1. Plan festlegen (beim ersten Start) ----------
ue = pd.read_csv("uebersicht_v5.csv", dtype={"teil": str})
zugelassen = ue[(ue["material"] == "Factor PP GF 30") & np.isclose(ue["masse_K"], 543.15)
                & np.isclose(ue["werkzeug_K"], 318.15) & (ue["umschalt_vol"] >= UMSCHALT_MIN)]
PLAN = "plan_v5.json"
if os.path.exists(PLAN):
    plan = json.load(open(PLAN, encoding="utf-8"))
    if plan["startwert"] != STARTWERT or plan["umschalt_min"] != UMSCHALT_MIN:
        raise RuntimeError("plan_v5.json passt nicht zu den Einstellungen dieser Zelle. Nichts gerechnet.")
else:
    reihenfolge = list(np.random.default_rng(STARTWERT).permutation(sorted(zugelassen["teil"])))
    plan = {"erstellt": time.strftime("%Y-%m-%d %H:%M:%S"), "startwert": STARTWERT, "umschalt_min": UMSCHALT_MIN,
            "regeln": "Material Factor PP GF 30, Masse 543.15 K, Werkzeug 318.15 K, Umschaltpunkt >= 98.5 %, "
                      "Ausschluss bei tatsächlicher / vorgegebener Füllzeit > 1.2",
            "n_bruecke": N_BRUECKE, "n_test": N_TEST, "reihenfolge": [str(t) for t in reihenfolge]}
    json.dump(plan, open(PLAN, "w", encoding="utf-8"), indent=1)
reihenfolge = plan["reihenfolge"]
print(f"Archiv: {len(ue)} Teile  |  zugelassen: {len(zugelassen)}  (ausgeschlossen: {len(ue) - len(zugelassen)})  |  Plan: {PLAN}")

# ---------- 2. Lesen über das Netz (nur die angefragten Bytes) ----------
class FernDatei(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos = url, 0
        antwort = self._hole(0, 0)
        bereich = antwort.headers.get("Content-Range", "")
        if antwort.status != 206 or "/" not in bereich:
            raise RuntimeError("Der Server liefert keine Teilbereiche.")
        self.groesse = int(bereich.split("/")[-1])
        antwort.read()
    def _hole(self, von, bis):
        for versuch in range(6):
            try:
                anfrage = urllib.request.Request(self.url, headers={"Range": f"bytes={von}-{bis}", "User-Agent": "flowsolver"})
                return urllib.request.urlopen(anfrage, timeout=120)
            except (urllib.error.URLError, TimeoutError, ConnectionError):
                if versuch == 5:
                    raise
                time.sleep(5 * (versuch + 1))
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, versatz, woher=0):
        self.pos = {0: versatz, 1: self.pos + versatz, 2: self.groesse + versatz}[woher]
        return self.pos
    def readinto(self, puffer):
        n = min(len(puffer), self.groesse - self.pos)
        if n <= 0:
            return 0
        for versuch in range(6):
            try:
                daten = self._hole(self.pos, self.pos + n - 1).read()
                break
            except Exception:
                if versuch == 5:
                    raise
                time.sleep(5 * (versuch + 1))
        puffer[:len(daten)] = daten
        self.pos += len(daten)
        return len(daten)

def oeffne_archiv():
    return zipfile.ZipFile(io.BufferedReader(FernDatei(URL), buffer_size=8 * 1024 * 1024))

def lese_liste(text, schluessel):
    zahlen, aktiv = [], False
    for z in text.splitlines():
        if z.startswith(schluessel):
            aktiv = True
            continue
        if aktiv:
            if z.strip().startswith("-"):
                zahlen.append(float(z.strip()[1:]))
            else:
                break
    return np.array(zahlen)

def vorgabe_aus_log(text):
    t = re.search(r"^\s*Fill time\s*=\s*([\d.]+)\s*s", text, re.MULTILINE)
    u = re.search(r"Volume filled at velocity/pressure switch-over\s*=\s*([\d.]+)", text)
    return float(t.group(1)), float(u.group(1)) / 100

# ---------- 3. Teile in der festen Reihenfolge laden, bis 30 die Regel bestehen ----------
print(f"{time.strftime('%H:%M:%S')}  lese Inhaltsverzeichnis ...", flush=True)
archiv = oeffne_archiv()
mitglieder = {}
for info in archiv.infolist():
    name = os.path.basename(info.filename)
    if "_step" in name and name.lower().rsplit(".", 1)[-1] in ("vtu", "yml", "log"):
        mitglieder.setdefault(name.split("_step")[0], {})[name.lower().rsplit(".", 1)[-1]] = info

lokal = threading.local()
def mein_archiv():
    if not hasattr(lokal, "z"):
        lokal.z = oeffne_archiv()
    return lokal.z

def hole(teil):
    ordner = os.path.join(ZIEL_NEU, teil)
    marke = os.path.join(ordner, "fertig.json")
    if os.path.exists(marke):
        return json.load(open(marke))
    os.makedirs(ordner, exist_ok=True)
    z, g = mein_archiv(), mitglieder[teil]
    for endung in ("yml", "log"):
        with z.open(g[endung]) as q, open(os.path.join(ordner, os.path.basename(g[endung].filename)), "wb") as d:
            shutil.copyfileobj(q, d)
    with tempfile.TemporaryDirectory() as tmp:
        roh = os.path.join(tmp, "roh.vtu")
        with z.open(g["vtu"]) as q, open(roh, "wb") as d:
            shutil.copyfileobj(q, d, 8 * 1024 * 1024)
        netz = meshio.read(roh)
    behalten = {n: w for n, w in netz.point_data.items() if "Block" not in n and "Time:" not in n}
    meshio.write(os.path.join(ordner, os.path.basename(g["vtu"].filename)),
                 meshio.Mesh(netz.points, [("tetra", netz.cells_dict["tetra"])], point_data=behalten))
    t_vorgabe, umschalt = vorgabe_aus_log(open(os.path.join(ordner, os.path.basename(g["log"].filename)), errors="ignore").read())
    info = {"teil": teil, "knoten": int(len(netz.points)), "t_vorgabe": t_vorgabe, "umschalt_anteil": umschalt,
            "verhaeltnis": float(np.max(behalten["Fill_time"])) / t_vorgabe, "mb": g["vtu"].compress_size / 1e6}
    json.dump(info, open(marke, "w"))
    return info

bruecke, ausgeschlossen, pos, start = [], [], 0, time.time()
while len(bruecke) < N_BRUECKE and pos < len(reihenfolge):
    stapel = reihenfolge[pos:pos + (N_BRUECKE - len(bruecke))]
    pos += len(stapel)
    with ThreadPoolExecutor(max_workers=PARALLEL_LADEN) as pool:
        ergebnisse = {t: r for t, r in zip(stapel, pool.map(hole, stapel))}
    for t in stapel:                                   # Reihenfolge des Plans bleibt erhalten
        (bruecke if ergebnisse[t]["verhaeltnis"] <= 1.2 else ausgeschlossen).append(ergebnisse[t])
    print(f"\r{time.strftime('%H:%M:%S')}  geladen: {pos}  |  Brücke: {len(bruecke)} von {N_BRUECKE}  |  "
          f"ausgeschlossen (Füllzeit > 1.2): {len(ausgeschlossen)}  |  {(time.time() - start) / 60:.0f} min      ", end="", flush=True)
print()
bruecke = bruecke[:N_BRUECKE]
plan["bruecke"] = [b["teil"] for b in bruecke]
plan["bruecke_ausgeschlossen"] = [a["teil"] for a in ausgeschlossen]
plan["test_beginnt_ab_position"] = pos
json.dump(plan, open(PLAN, "w", encoding="utf-8"), indent=1)

# ---------- 4. Kontrolle nur mit Moldflow-Daten: Ende der Füllung wie bei deinen 196? ----------
alt = pd.read_csv("pruefung_196.csv")
v_neu = pd.Series([b["verhaeltnis"] for b in bruecke + ausgeschlossen])
print("\nTatsächliche / vorgegebene Füllzeit (nur Moldflow):")
print(f"  deine 196:  Median {alt['verhaeltnis'].median():.3f}, über 1.2: {(alt['verhaeltnis'] > 1.2).sum()} von {len(alt)}")
print(f"  neue Teile: Median {v_neu.median():.3f}, über 1.2: {(v_neu > 1.2).sum()} von {len(v_neu)}")
print(f"Knoten je Teil: neue Median {np.median([b['knoten'] for b in bruecke]):.0f}, größtes {max(b['knoten'] for b in bruecke)}")

# ---------- 5. Runde 10 unverändert rechnen ----------
import vergleich
vergleich = importlib.reload(vergleich)
from vergleich import vergleiche
def pruefsumme(pfad):
    return hashlib.sha256(open(pfad, "rb").read()).hexdigest()
VERGLEICH_SUMME = pruefsumme(vergleich.__file__)
code = open(SOLVER_DATEI, encoding="utf-8").read()
glatt = "\n".join(z.rstrip() for z in code.replace("\r\n", "\n").split("\n")).strip() + "\n"
summe = hashlib.sha256(glatt.encode("utf-8")).hexdigest()
print(f"\nSolver {SOLVER_DATEI}: gleich der im Chat geprüften Datei: {'ja' if summe == SUMME_CHAT else 'NEIN'}")
if summe != SUMME_CHAT:
    raise RuntimeError("Das ist nicht der Stand von Runde 10. Nichts gerechnet.")

STARTER = '''
import json
import numpy as np
from solver import solver
p = json.load(open("parameter.json"))
t = solver(np.load("punkte.npy"), np.load("tetras.npy"), np.load("anspritz.npy"), p["t_vorgabe"], p["umschalt_anteil"])
np.save("t_solver.npy", np.asarray(t, dtype=float))
'''

def lade_neu(teil):
    ordner = os.path.join(ZIEL_NEU, teil)
    netz = meshio.read(glob.glob(os.path.join(ordner, "*.vtu"))[0])
    info = json.load(open(os.path.join(ordner, "fertig.json")))
    return {"punkte": netz.points, "tetras": netz.cells_dict["tetra"],
            "anspritz": lese_liste(open(glob.glob(os.path.join(ordner, "*.yml"))[0]).read(), "inlet_location"),
            "t_vorgabe": info["t_vorgabe"], "umschalt_anteil": info["umschalt_anteil"],
            "t_ref": np.asarray(netz.point_data["Fill_time"], dtype=float)}

def rechne(teil):
    ziel = os.path.join(KNOTEN, f"{teil}.npy")
    zeile = {"teil": teil, "meldung": ""}
    t0 = time.time()
    try:
        d = lade_neu(teil)
        if os.path.exists(ziel):
            t = np.load(ziel).astype(float)
        else:
            with tempfile.TemporaryDirectory() as tmp:
                open(os.path.join(tmp, "solver.py"), "w", encoding="utf-8").write(code)
                open(os.path.join(tmp, "starter.py"), "w", encoding="utf-8").write(STARTER)
                for k in ("punkte", "tetras", "anspritz"):
                    np.save(os.path.join(tmp, f"{k}.npy"), d[k])
                json.dump({"t_vorgabe": d["t_vorgabe"], "umschalt_anteil": d["umschalt_anteil"]}, open(os.path.join(tmp, "parameter.json"), "w"))
                lauf = subprocess.run([sys.executable, "starter.py"], cwd=tmp, capture_output=True, text=True,
                                      encoding="utf-8", errors="replace", timeout=ZEIT_TEIL)
                if lauf.returncode != 0:
                    raise RuntimeError(lauf.stderr[-800:])
                t = np.load(os.path.join(tmp, "t_solver.npy"))
            np.save(ziel, t.astype(np.float32))
        e = vergleiche(t, d["t_ref"], d["punkte"], d["anspritz"])
        zeile.update({k: float(v) * 100 for k, v in e.items()})
        T = float(d["t_ref"].max())
        zeile["rrmse"] = float(np.sqrt(np.mean((t - d["t_ref"]) ** 2)) / T)
    except Exception as ex:
        zeile["meldung"] = repr(ex)[:300]
    zeile["dauer"] = round(time.time() - t0, 1)
    return zeile

teile = [b["teil"] for b in bruecke]
print(f"{time.strftime('%H:%M:%S')}  rechne {len(teile)} Teile, {PARALLEL_RECHNEN} gleichzeitig", flush=True)
zeilen, start = [], time.time()
with ThreadPoolExecutor(max_workers=PARALLEL_RECHNEN) as pool:
    for i, a in enumerate(as_completed([pool.submit(rechne, t) for t in teile]), 1):
        zeilen.append(a.result())
        rest = (len(teile) - i) * (time.time() - start) / i / 60
        print(f"\r{time.strftime('%H:%M:%S')}  {i} von {len(teile)}  |  läuft seit {(time.time() - start) / 60:.0f} min, noch etwa {rest:.0f} min (grob)      ", end="", flush=True)
print()
if pruefsumme(vergleich.__file__) != VERGLEICH_SUMME:
    raise RuntimeError("vergleich.py hat sich während des Laufs geändert.")
tab = pd.DataFrame(zeilen)
tab.to_csv(os.path.join(ORDNER, "bruecke_v5.csv"), index=False)

# ---------- 6. Vergleich ----------
gut = tab[tab["meldung"] == ""].copy()
for _, z in tab[tab["meldung"] != ""].iterrows():
    print(f"NICHT GERECHNET {z['teil'][:8]}: {z['meldung'][:150]}")
F = ["front_25", "front_50", "front_75"]
rng = np.random.default_rng(0)
boot = [rng.choice(gut["mittel_abw"].values, len(gut)).mean() for _ in range(5000)]
tief = gut[F].min(axis=1)
print("\n" + "=" * 100)
print(f"RUNDE 10 AUF {len(gut)} NEUEN TEILEN (Brücke, Zenodo v5)")
print("=" * 100)
print(f"mittlere Abweichung:          {gut['mittel_abw'].mean():.2f} %   (90-%-Bereich durch Zufall bei 30 Teilen: "
      f"{np.percentile(boot, 5):.2f} bis {np.percentile(boot, 95):.2f} %)   Median {gut['mittel_abw'].median():.2f} %")
print(f"Fronten 25 / 50 / 75 %:       {gut['front_25'].mean():.1f} / {gut['front_50'].mean():.1f} / {gut['front_75'].mean():.1f}")
print(f"alle Fronten über 90 %:       {(tief > 90).sum()} von {len(gut)}  ({(tief > 90).mean() * 100:.0f} %)   |   eine unter 80 %: {(tief < 80).sum()}")
print(f"RRMSE:                        Median {gut['rrmse'].median():.3f}, unter 0.1: {(gut['rrmse'] < 0.1).sum()} von {len(gut)}")
print("\nzum Vergleich:")
print("  alter Test, 93 Teile:       1.96 %, Median 1.71 %, Fronten 92.0 / 94.8 / 96.8, alle über 90: 74 %, RRMSE Median 0.024")
print("  Entwicklung, 100 Teile:     1.63 %, Fronten 93.9 / 95.7 / 97.3, alle über 90: 84 %")
print(f"\nRechenzeit: längstes Teil {gut['dauer'].max():.0f} s, Median {gut['dauer'].median():.0f} s")
print(f"Ergebnisse: {ORDNER}/bruecke_v5.csv, Füllzeiten je Knoten in {KNOTEN}, Plan in {PLAN}")
print(f"Späterer Test: die nächsten {N_TEST} Teile der Reihenfolge ab Position {pos}, die die Regel bestehen. Noch nicht geladen.")
