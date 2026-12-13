## Iteration 4 – Auswertung

**Messung:** übernommen, aber knapp. Schwache Teile 3.01 → 2.99 %, gute 1.19 → 1.20 %. Der Gewinn kommt allein von 00010789 (2.51 → 2.42). Drei gute Teile sind leicht schlechter (00010017 +0.03, 00010788 +0.01, 00010464 +0.01). Die Ursache der schwachen Teile ist damit nicht behoben.

**Was geändert wurde:** Die Stufen-Bremse (0.6 / 0.8) gilt nur noch so stark, wie es die relative Dicke gegenüber der größten regionalen Dicke stromauf rechtfertigt. Keine neue Konstante. Die Regel stützt sich auf ein einziges Teil.

**Befunde (gemessen):**
- 00010432, 00010789 und 00010042 haben je zwei große Fehlergebiete (je etwa 9 % der Knoten): eines 8 bis 11 Punkte zu früh, eines 6 bis 13 zu spät. Es ist ein Fehler der Aufteilung auf zwei Wege.
  - 00010432: ferner Teil der 7-mm-Masse zu spät, 3.4-mm-Bereich darum zu früh.
  - 00010042: Schiene rechts vom Anspritzpunkt 12.6 Punkte zu spät, Körper daneben 9.4 zu früh, bei fast gleicher Dicke.
- Bereiche hinter einer Verengung sind in 12 von 13 Teilen 1 bis 2.7 Punkte zu früh.
- Ohne Stufen wird nur 00010789 besser (2.25). Alle anderen werden schlechter: 00010912 4.38, 00010873 1.32, 00010017 1.79.
- Die Netze haben etwa 10 Knotenlagen über die Dicke. Das Lagenmaß h/a zeigt nur 3 bis 6.

**Was nicht trägt:**
- Eintrittsverlust für Verengungen: hergeleitete Stärke wirkungslos, dreifache Stärke uneinheitlich (00010788 1.16, 00010873 1.29).
- Zusätzlicher Rückstand an Kanten und in Kantenzonen, vier Varianten nachträglich auf die Ergebnisse gerechnet: höchstens 0.03 Punkte, teils schlechter.
- Vermutung „grobes Netz macht dünne Wände steifer": durch die 10 Lagen widerlegt.
- Lagenmaß aus der Tetraederhöhe: neutral, im Code abgeschaltet (`_LAGEN_HOEHE = False`).

**Plan für Iteration 5:**
1. Stufen ganz auf die Dicke stromauf umstellen und die Grenze 2.7 mm prüfen (00010483, 00010765, 00010912, 00010361). Dünne Bereiche sind auch in dicken Teilen zu früh.
2. Prüfen, ob die Bremse mit dem Dickenverhältnis wachsen muss (00010912: 1.85 mm hinter 19 mm).
3. 00010042 und 00010432: Druckfeld und Leitfähigkeit entlang beider Wege ausgeben, bevor etwas geändert wird.
4. Zeitplanung: Ein Lauf dauert in der Sandbox etwa die Hälfte der Messzeit, fünf bis sechs Läufe je Analyse.