## Iteration 2 – Auswertung

**Messung:** übernommen. Schwache Teile 3.54 → 3.35 %, gute 1.19 → 1.19 %. Der Gewinn kommt allein von 00010912 (5.36 → 4.40), die anderen vier schwachen Teile sind unverändert. Größte Verschlechterung bei den guten: 00010873 mit +0.06.

**Ursache bei 00010912 (gemessen):** Stab 5×5 mm mündet in einen 19-mm-Würfel. Moldflow füllt den Würfel als Strang entlang der Achse (Spitze 15 mm weit nach 10 % des Volumens), danach radial nach außen. Der Solver füllte ihn als Halbkugel und Pfropfen. Die Mündungserkennung von Runde 7 findet diese Mündung nicht, weil die regionale Dicke den Sprung verschmiert.

**Was geändert wurde:** freier Strang ohne Mündungserkennung. Jeder Knoten bekommt beim Füllen eine Strombreite und eine Richtung; wo die Wand deutlich dicker ist als der Strom, ist die Querleitfähigkeit kleiner, bis die Umgebung gefüllt ist. `_STROM_C` und `_STROM_BETA` sind nur an 00010912 eingestellt (empirisch).

**Offen und ehrlich:**
- Im Hohlraum des Anspritzpunkts ist der Strang abgeschaltet (empirisch). Ohne diese Sperre und ohne Abklingen: 00010789 1.95, 00010392 2.59, 00010912 3.10, aber 00010432 4.75 und 00010042 4.12.
- 00010912 fällt mit Sperre auf 4.64 (ohne Abklingen) bzw. 4.40 (mit) zurück, obwohl der Würfel 46 mm vom Anspritzpunkt liegt. Den Grund habe ich nicht gefunden.
- Die Sperre greift zu weit: bei 00010432, 00010789 und 00010392 ist der Strang jetzt praktisch aus.

**Was nicht trägt:**
- Mobilität nur aus benetzten Wänden (psi je Schritt neu): 5.60 statt 5.36.
- `_F_MAX` 2.2: 5.29.
- Stärkere oder weitere feste Zonen: bei 00010912 wirkungslos.
- Längsleitfähigkeit erhöhen statt quer senken: 00010042 6.30, 00010789 3.40.

**Plan für Iteration 3:**
1. Variante ohne Sperre und mit Sperre auf 00010912 mit Ausgabe von `fr_n`, `b_n`, `d_n` rechnen und knotenweise vergleichen.
2. Nahbereich klären: Wo liegen die Strangknoten bei 00010789/00010392 (Gewinn) und bei 00010432/00010042 (Schaden)? Verdacht: Der Anspritzknoten liegt an einer Kante, seine Kugeldicke ist zu klein und setzt eine falsche Strombreite.
3. Sperre durch eine hergeleitete Startbedingung ersetzen, zum Beispiel Strombreite am Anspritzpunkt aus der Punktquelle (Breite etwa 1.15 × Abstand).
4. Erst danach `_STROM_BETA` und `_STROM_C` an mehreren Teilen prüfen.