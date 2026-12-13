Ich beginne mit einem Überblick über das Modul `daten` und die Teile.

---

## Iteration 1 – Auswertung

**Messung:** übernommen. Schwache Teile 3.62 → 3.54 %, gute 1.23 → 1.19 %. Größte Verschlechterung bei den guten Teilen: 00010017 mit +0.07.

**Was geändert wurde:** Nur die Verdichtung S. Der erstarrte Anteil wird jetzt mit dem Wärmeübergang berechnet (Tiefe unter 134 °C aus der analytischen Lösung mit HTC), der Faktor 0.6 entfällt. Vorher lag T_solver/t_vorgabe bei kurzen Füllzeiten fast immer bei 1.023, Moldflow liegt bei meinen Teilen zwischen 1.009 und 1.032. Das ist ein allgemeiner Zeitfehler, nicht die Ursache der schwachen Teile.

**Befunde zur eigentlichen Ursache (gemessen):**
- Der Fehler der schwachen Teile steckt in der Reihenfolge, nicht in der Zeitskala: Bei perfekter Reihenfolge blieben nur 0.8 bis 1.3 von 3 bis 5 Punkten.
- 00010912: In Moldflow stocken die dünn eingestuften Bereiche zwischen 40 und 80 % der Füllzeit (gefüllt 40 / 45 / 49 %), im Solver laufen sie weiter (41 / 52 / 66 %). Randknoten sind im Mittel 4.4 Punkte zu früh, der Kern stimmt.
- 00010392: Die dicken Massen neben dem Anspritzpunkt füllt der Solver etwa 1.4 Punkte zu früh, die 3-mm-Platte 2.6 Punkte zu spät. Der Versatz entsteht in den ersten 20 % der Füllzeit. Bei 00010432 zeigt die Karte ein ähnliches Muster, weniger sicher.
- Der Wandrückstand gegen den Kern beträgt in Moldflow fast überall 0.36 bis 0.40 h × Langsamkeit. Im Solver ist er in dicken Bereichen kleiner (0.17 bis 0.35).

**Was nicht trägt:**
- Stärke und Begrenzung der Quellströmungs-Korrektur (_FORM_QUELL, Begrenzung auf 0.1 T): unter 0.1 Punkte.
- _F_MIN (0.15 → 0.02): keine Wirkung.
- Abgekühlte Wandschicht in der Fluidität statt der Stufen-Faktoren (hergeleitet): Summe der schwachen Teile unverändert (00010789 −0.27, die anderen vier +0.03 bis +0.11), 00010017 +0.13. Steht im Code, ist abgeschaltet (_WANDSCHICHT = False).

**Plan für Iteration 2:**
1. 00010912 klären: Sind die „dünnen" Bereiche Kanten und Ecken des Klotzes oder echte dünne Wände? Karte und Kantenmaß.
2. Prüfen, ob die Darcy-Leitfähigkeit in dicken, nicht spaltartigen Bereichen den Druck am Anspritzpunkt überschätzt und so Schmelze in dünne Nachbarn drückt. Dazu das Druckfeld aus dem Solver ausgeben.
3. 00010392: Leitfähigkeit an der Mündung Platte/Masse prüfen (Regel „zwei größte Knotenwerte" für h_e, Glättung von corr).
4. S weiter verbessern: 00010017 und 00010042 liegen jetzt 1.2 und 0.65 Prozentpunkte unter Moldflow. Druckanteil aus dem Druckfeld mit 0.010 % pro bar testen.