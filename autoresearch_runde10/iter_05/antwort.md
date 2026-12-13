## Iteration 5 – Auswertung

**Messung:** übernommen. Die 25-%-Front von 00010432 steigt von 75.7 auf 82.3 % (voraus 17.2 → 12.8, hinterher 11.3 → 7.2), die 50-%-Front von 82.7 auf 85.7, die 75-%-Front fällt leicht von 94.4 auf 94.2. Die Abweichung sinkt von 3.21 auf 2.75 %. Die anderen 12 Teile sind unverändert, weil die Regel dort nicht greift. Ob sie anderen Geometrien hilft, zeigt diese Messung deshalb nicht.

**Ursache bei 00010432 (gemessen):**
- Der Anspritzpunkt liegt 1.5 mm neben der Stirnwand einer rund 15 mm dicken Masse.
- Moldflow füllt zuerst den Kern der Masse. Die wandnahen Ränder und der dünner werdende Arm daneben bleiben lange liegen (Arm bei 25 bis 48 % der Füllzeit, Solver 10 bis 25 %).
- Der Solver füllte kugelförmig um den Anspritzpunkt.

**Was geändert wurde:** Nahe am Anspritzpunkt gilt `kel = min(kel, 0.5 d² / eta)`, mit d als Wandabstand.
- Hergeleitet: Eine Darcy-Strömung mit k ~ d² gibt die Stokes-Lösung der Punktquelle in einer haftenden Wand genau wieder (Fluss ~ cos², Druck ~ 1/r³). Der Faktor 0.5 liegt im hergeleiteten Bereich 0.25 bis 0.625; gemessen ist 0.25 schlechter, 0.625 gleich.
- Empirisch, nur an 00010432 eingestellt: die Reichweite (2 bis 3 lokale Dicken) und die Grenze, ab der die Regel greift (Dicke der Masse entlang der Normale geteilt durch Wanddicke am Anspritzknoten über 2 bis 3; hier 3.71).
- Die Werte der anderen Teile (1.0 bis 1.5) stammen aus den Befunden der Entwickler; ich habe sie nicht nachgerechnet.

**Was nicht trägt (nur 00010432, Front 25 %):**
- Kegel 3 cos² um die Normale: 73.0; nur als Bremse: 77.5; Achse zum Schwerpunkt: 75.6.
- Strang ohne Sperre: 66.1.
- Formfaktor nach oben offen: 75.2; stärker: 75.8.
- Ohne Anspritzzone: 75.8.
- Nur wo das Netz die Dicke auflöst: 80.9, schwächer als ohne diese Einschränkung.

**Offen:**
- Auf das ganze Teil angewendet wird 00010432 noch besser (2.52 %, Fronten 82.3 / 88.0 / 94.2). Das geht über die Herleitung hinaus und ist an keinem anderen Teil geprüft, deshalb nicht übernommen.
- `h_e` als Mittel der vier Knoten statt der zwei größten: 3.02 statt 3.21 %, ebenfalls nur hier gerechnet.

**Nächste Schritte, falls weitergearbeitet wird:**
1. Die Grenze 2 bis 3 an Teilen mit Werten zwischen 1.5 und 3 prüfen.
2. Die Variante für das ganze Teil und `h_e` als Mittel auf allen Teilen messen.