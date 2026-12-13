# =====================================================================================================
# ÜBERBLICK ÜBER DEN GROSSEN AUGSBURGER DATENSATZ, OHNE IHN HERUNTERZULADEN
# Zenodo "Injection Molding Simulations" v5 (Greif, Meyer): data.zip, 32.8 GB.
# Gelesen werden nur: das Inhaltsverzeichnis des Archivs, alle LOG- und YML-Dateien (klein, zusammen
# einige zehn MB) und EINE VTU-Datei eines Teils, das du schon hast (zum Vergleich Moldflow gegen Moldflow).
# Es wird kein Solver gerechnet und von den neuen Teilen keine Füllzeit aus der VTU gelesen.
# Ergebnis: Ausgabe hier und die Tabelle uebersicht_v5.csv.
# =====================================================================================================
import os, io, re, glob, time, shutil, tempfile, threading, zipfile, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
try:
    import meshio
except ImportError:
    raise RuntimeError("meshio fehlt. Einmal in einer eigenen Zelle ausführen: %pip install meshio")

URL = "https://zenodo.org/records/18598121/files/data.zip?download=1"
PARALLEL = 4
ZIEL = "spritzguss_daten"          # deine 196 Teile

# ---------- Lesen über das Netz, nur die angefragten Bytes (HTTP-Range) ----------
class FernDatei(io.RawIOBase):
    def __init__(self, url):
        self.url, self.pos = url, 0
        antwort = self._hole(0, 0)
        bereich = antwort.headers.get("Content-Range", "")
        if antwort.status != 206 or "/" not in bereich:
            raise RuntimeError("Der Server liefert keine Teilbereiche, ein Überblick ohne vollen Download geht nicht.")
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

def oeffne_archiv(puffer_mb=1):
    return zipfile.ZipFile(io.BufferedReader(FernDatei(URL), buffer_size=puffer_mb * 1024 * 1024))

# ---------- 1. Inhaltsverzeichnis ----------
print(f"{time.strftime('%H:%M:%S')}  lese Inhaltsverzeichnis ...", flush=True)
archiv = oeffne_archiv()
infos = archiv.infolist()
print(f"Archiv: {archiv.fp.raw.groesse / 1e9:.1f} GB gepackt, {sum(i.file_size for i in infos) / 1e9:.1f} GB entpackt, {len(infos)} Einträge")
endungen = pd.Series([os.path.basename(i.filename).lower().rsplit(".", 1)[-1] if "." in os.path.basename(i.filename) else "(ordner)" for i in infos])
print("Dateitypen:", endungen.value_counts().to_dict())
print("Beispiele für Pfade:", [i.filename for i in infos[:4]])

gruppen = {}
for info in infos:
    name = os.path.basename(info.filename)
    if "_step" not in name:
        continue
    endung = name.lower().rsplit(".", 1)[-1]
    if endung in ("vtu", "yml", "log"):
        gruppen.setdefault(name.split("_step")[0], {}).setdefault(endung, []).append(info)

alt = pd.read_csv("pruefung_196.csv")["teil"].astype(str)
alt_nummern = set(alt.str[:8])
alt_schluessel = set(alt)
yml_alt = {os.path.basename(p).split("_step")[0][:8]: p for p in glob.glob(f"{ZIEL}/**/*.yml", recursive=True)}
log_alt = {os.path.basename(p).split("_step")[0][:8]: p for p in glob.glob(f"{ZIEL}/**/*.log", recursive=True)}
vtu_alt = {os.path.basename(p).split("_step")[0][:8]: p for p in glob.glob(f"{ZIEL}/**/*.vtu", recursive=True)}

# ---------- 2. Alle LOG- und YML-Dateien lesen ----------
muster = {
    "version": r"Version:\s*(.+)",
    "material": r"Trade name\s+(.+)",
    "masse_K": r"Melt temperature\s*=\s*([\d.]+)",
    "werkzeug_K": r"Mold temperature\s*=\s*([\d.]+)",
    "fuellzeit_s": r"^\s*Fill time\s*=\s*([\d.]+)\s*s",
    "umschalt_vol": r"Volume filled at velocity/pressure switch-over\s*=\s*([\d.]+)",
}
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

def kennwerte_log(text):
    e = {}
    for name, m in muster.items():
        t = re.search(m, text, re.MULTILINE)
        e[name] = t.group(1).strip() if t else None
    befehl = next((z for z in text.splitlines() if "mhb3d" in z.lower()), "")
    e["analysen"] = " ".join(sorted(f for f in ("-fill", "-pack", "-cool", "-warp") if f in befehl))
    return e

lokal = threading.local()
def mein_archiv():
    if not hasattr(lokal, "z"):
        lokal.z = oeffne_archiv()
    return lokal.z

def lies_teil(k):
    g, z = gruppen[k], mein_archiv()
    e = {"teil": k, "nummer": k[:8], "bei_dir": k[:8] in alt_nummern, "gleicher_schluessel": k in alt_schluessel,
         "anzahl_vtu": len(g.get("vtu", [])), "hat_yml": "yml" in g, "hat_log": "log" in g}
    if "vtu" in g:
        e["vtu_mb_gepackt"] = max(i.compress_size for i in g["vtu"]) / 1e6
        e["vtu_mb"] = max(i.file_size for i in g["vtu"]) / 1e6
    if "log" in g:
        e.update(kennwerte_log(z.read(g["log"][0]).decode("utf-8", "ignore")))
    if "yml" in g:
        ort = lese_liste(z.read(g["yml"][0]).decode("utf-8", "ignore"), "inlet_location")
        e["anspritz"] = ort
        if e["bei_dir"] and e["nummer"] in yml_alt:
            ort_alt = lese_liste(open(yml_alt[e["nummer"]]).read(), "inlet_location")
            e["gleicher_anspritzpunkt"] = bool(len(ort) == len(ort_alt) and np.allclose(ort, ort_alt, atol=1e-3))
    return e

teile = sorted(gruppen)
print(f"\n{time.strftime('%H:%M:%S')}  lese LOG und YML von {len(teile)} Teilen, {PARALLEL} gleichzeitig ...", flush=True)
zeilen, start = [], time.time()
with ThreadPoolExecutor(max_workers=PARALLEL) as pool:
    for i, a in enumerate(as_completed([pool.submit(lies_teil, k) for k in teile]), 1):
        zeilen.append(a.result())
        if i % 10 == 0 or i == len(teile):
            print(f"\r{time.strftime('%H:%M:%S')}  {i} von {len(teile)}  |  läuft seit {(time.time() - start) / 60:.1f} min      ", end="", flush=True)
print()
ue = pd.DataFrame(zeilen).sort_values("teil")
for s in ("masse_K", "werkzeug_K", "fuellzeit_s", "umschalt_vol"):
    ue[s] = pd.to_numeric(ue[s], errors="coerce")
ue.drop(columns=["anspritz"]).to_csv("uebersicht_v5.csv", index=False)

# ---------- 3. Auswertung ----------
neu = ue[~ue["bei_dir"]]
da = ue[ue["bei_dir"]]
voll = ue["hat_yml"] & ue["hat_log"] & (ue["anzahl_vtu"] > 0)
print("\n" + "=" * 100)
print(f"Teile im Archiv: {len(ue)}  |  vollständig (VTU, YML, LOG): {voll.sum()}  |  mehr als eine VTU: {(ue['anzahl_vtu'] > 1).sum()}")
print(f"Geometrie schon bei dir: {len(da)} (davon gleicher Dateiname: {da['gleicher_schluessel'].sum()})  |  deine 196, die hier fehlen: {len(alt_nummern - set(ue['nummer']))}")
print(f"NEUE Geometrien: {len(neu)}  |  vollständig: {voll[~ue['bei_dir']].sum()}")
print(f"VTU der neuen Teile: {neu['vtu_mb_gepackt'].sum() / 1e3:.1f} GB gepackt, {neu['vtu_mb'].sum() / 1e3:.1f} GB entpackt, "
      f"je Teil Median {neu['vtu_mb'].median():.0f} MB, größte {neu['vtu_mb'].max():.0f} MB")

print("\nEinstellungen laut LOG (alle Teile im Archiv):")
for s in ("version", "material", "masse_K", "werkzeug_K", "analysen"):
    print(f"  {s:12s} {ue[s].value_counts(dropna=False).to_dict()}")
alt_tab = pd.read_csv("pruefung_196.csv")
print("\nVorgegebene Füllzeit in s (aus dem LOG, keine Ergebnisse):")
print(f"  neue Teile:   {neu['fuellzeit_s'].describe()[['count', 'min', '25%', '50%', '75%', 'max']].round(3).to_dict()}")
print(f"  deine 196:    {alt_tab['fuellzeit_s'].describe()[['count', 'min', '25%', '50%', '75%', 'max']].round(3).to_dict()}")
print(f"Umschaltpunkt (Volumen %), neue Teile: Median {neu['umschalt_vol'].median():.2f}, kleinster {neu['umschalt_vol'].min():.2f}")

if len(da):
    print("\nTeile, die du schon hast, im Vergleich:")
    print(f"  gleicher Anspritzpunkt: {da['gleicher_anspritzpunkt'].sum()} von {da['gleicher_anspritzpunkt'].notna().sum()}")
    vorgabe_alt = alt_tab.assign(nummer=alt_tab["teil"].astype(str).str[:8]).set_index("nummer")["fuellzeit_s"]
    gleiche_zeit = np.isclose(da["fuellzeit_s"].values, vorgabe_alt.reindex(da["nummer"]).values)
    print(f"  gleiche vorgegebene Füllzeit: {gleiche_zeit.sum()} von {len(da)}")
    for k in da["teil"].head(1):
        if k[:8] in log_alt:
            print(f"  Analysen im LOG, {k[:8]}: hier '{da.set_index('teil').loc[k, 'analysen']}', bei dir '{kennwerte_log(open(log_alt[k[:8]], errors='ignore').read())['analysen']}'")

    # Moldflow gegen Moldflow: dasselbe Teil aus beiden Datensätzen, nur Füllzeit
    kand = da[da["gleicher_anspritzpunkt"] == True].sort_values("vtu_mb_gepackt")
    if len(kand) and kand.iloc[0]["nummer"] in vtu_alt:
        k = kand.iloc[0]["teil"]
        info = max(gruppen[k]["vtu"], key=lambda i: i.file_size)
        print(f"\n{time.strftime('%H:%M:%S')}  lade eine VTU zum Vergleich: {k[:8]}, {info.compress_size / 1e6:.0f} MB ...", flush=True)
        with tempfile.TemporaryDirectory() as tmp:
            roh = os.path.join(tmp, "v5.vtu")
            with oeffne_archiv(8).open(info) as quelle, open(roh, "wb") as ziel:
                shutil.copyfileobj(quelle, ziel, 8 * 1024 * 1024)
            n5 = meshio.read(roh)
        n_alt = meshio.read(vtu_alt[k[:8]])
        felder_zeit = [f for f in n5.point_data if "Block" in f or "Time:" in f]
        print(f"  Felder in der großen VTU: {len(n5.point_data)}, davon je Zeitschritt: {len(felder_zeit)}")
        print(f"  Endfelder: {[f for f in n5.point_data if f not in felder_zeit]}")
        if len(n5.points) == len(n_alt.points) and np.allclose(n5.points, n_alt.points, atol=1e-6):
            a = np.asarray(n5.point_data["Fill_time"], float)
            b = np.asarray(n_alt.point_data["Fill_time"], float)
            print(f"  gleiches Netz: ja  |  Füllzeit: Ende {a.max():.4f} s hier, {b.max():.4f} s bei dir  |  "
                  f"mittlerer Unterschied {np.abs(a - b).mean() / b.max() * 100:.3f} % der Füllzeit, größter {np.abs(a - b).max() / b.max() * 100:.3f} %")
        else:
            print(f"  gleiches Netz: NEIN ({len(n5.points)} gegen {len(n_alt.points)} Knoten)")
print("\nTabelle: uebersicht_v5.csv")
