## Iteration 3 – Auswertung

**Messung:** übernommen. Schwache Teile 3.35 → 3.01 %, gute 1.19 → 1.19 % (größte Änderung +0.01). Der Gewinn kommt von 00010912 (4.40 → 3.20), 00010392 (3.19 → 2.85) und 00010042 (3.43 → 3.29). 00010432 und 00010789 sind unverändert.

**Was geändert wurde:** Eintrittsverlust hinter Erweiterungen von dünn nach dick. Jeder Knoten bekommt beim Füllen eine Strombreite `bx`, die Leitfähigkeit wird mit (bx/h)³ multipliziert. Ausgenommen sind der freie Strang, die Eintrittszonen und die Blase am Anspritzpunkt. C = 1.18 und der Exponent 3 sind aus der Stokes-Strömung durch einen Schlitz hergeleitet, nicht eingestellt. Mit C = 0.9 und 1.5 bleibt der Gewinn: 00010912 3.28 / 2.83, 00010392 2.64 / 2.97.

**Befunde (gemessen):**
- Am Anspritzpunkt dringt Moldflow tiefer ein als der Solver, wenn Platz ist. Tiefe/Breite bei 2 % Volumen: 1.7 bis 2.2 gegen 1.1 bis 1.6 (00010912, 00010432, 00010873, 00010464).
- 00010042: Der Solver füllt rechts die Schiene über den dicken Körper zu früh und den dünnen Streifen direkt vom Anspritzpunkt zu spät (je über 6 Punkte). Links stimmt es.
- 00010392: Platte neben dem Anspritzpunkt über 6 Punkte zu spät, dicke Massen 1.5 zu früh.
- Der Würfel von 00010912 reagiert sehr empfindlich auf kleine Änderungen (3.1 bis 5.2).

**Was nicht trägt (zurückgenommen):**
- Anspritzzone bis zur freien Tiefe vergrößert: 00010432 4.01 statt 3.21, vermutlich weil der feste Tensor auch nach dem Füllen bremst.
- Sperre des Strangs durch die Anspritzblase ersetzt, Strang nur bei seitlich freier Lage: 3.34, kein Gewinn. 00010789 verliert dabei alle Strangknoten.
- Eintrittsverlust ohne Ausnahme im freien Strang: 00010912 5.19.
- Ohne Sperre: 3.21 im Mittel, aber 00010432 4.14 und 00010042 3.76.

**Offen:** Ohne Sperre gewinnt 00010789 0.5 Punkte (2.01); ob das an der Sperre selbst oder an wandgebundenen Strangknoten liegt, ist ungeklärt.

**Plan für Iteration 4:**
1. Eintrittsverlust auch für Verengungen (dick nach dünn, gleiche 0.42 b) prüfen.
2. 00010789: Karte der Strangknoten ohne Sperre, dann hergeleitete Regel statt R_g-Sperre.
3. 00010432: Strang entlang der Normale mit Abklingen statt festem Tensor.
4. 00010042 rechts: Karte der zweiten Scheibe, Dicke des Streifens prüfen.
5. Prüfen, ob die Stufen-Faktoren (0.6 / 0.8) noch nötig sind.