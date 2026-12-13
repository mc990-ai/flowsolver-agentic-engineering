# FlowSolver – Füllzeitberechnung für Spritzgussteile, gemessen an Moldflow

> **English summary.** FlowSolver is an open, physics-based solver that computes the fill time at every node of an injection-molded part. It is measured against Moldflow simulations from two public datasets of the University of Augsburg. On 123 parts that were never used during development, its fill times deviate from Moldflow by 1.93 % of the total fill time on average, and 97.6 % of the nodes are within 10 %.
>
> The solver code was created in agentic LLM loops: nine semi-automatic rounds, then an automatic loop, followed by one final run with a targeted task. Every version was measured with the same comparison function, which was fixed at the start and is verified by a checksum on every run. The solver was developed on 100 parts; the test parts stayed sealed until the end. A gap in the harness's check of the solver code was found during code review. It was closed afterwards and the measurements were rechecked and reverified. No version of the solver had used the gap.
>
> This is a proof of concept for one material (PP GF30) and one operating point (270 °C melt, 45 °C mold), and it covers the fill time only. I have closed the project for now; it could be continued with data for further materials and operating points. The rest of this README is in German.

Ein offener, physikbasierter Löser, der für Spritzgussteile die Füllzeit an jedem Knoten berechnet und dafür an Moldflow-Simulationen gemessen wird. Er gilt für ein Material (PP GF30) und einen Betriebspunkt (270 °C Schmelze, 45 °C Werkzeug); Material und Temperaturen stehen fest im Code (siehe [Grenzen](#grenzen)).

![Teil 00010262: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/beispiel.png)

*Beispielsimulation aus dem Entwicklungsdatensatz (Teil 00010262)*

## Ergebnis auf einen Blick

Hauptergebnis ist die Zeile **Ungesehen gesamt**: 123 Teile, die während der Entwicklung nie verwendet und am Ende einmal gerechnet wurden.

Was in den Spalten steht (T = Gesamtfüllzeit des Teils laut Moldflow):

- **Mittlere Abweichung:** Abweichung der Füllzeit des Lösers von Moldflow an jedem Knoten, in Prozent von T. Gemittelt wird zuerst über alle Knoten eines Teils, dann über die Teile.
- **Knoten innerhalb 10 %:** Anteil der Knoten, deren Füllzeit höchstens 10 % von T von Moldflow abweicht.
- **Fronten 25 / 50 / 75 %:** Überdeckung der Fließfront zu drei Zeitpunkten: Knoten, die bei Löser und Moldflow gefüllt sind, geteilt durch die Knoten, die bei mindestens einem gefüllt sind.
- **RRMSE (Median):** Wurzel aus der mittleren quadrierten Abweichung je Knoten, geteilt durch T. Angegeben ist der Median über die Teile.

| Datensatz | Teile | Mittlere Abweichung | Knoten innerhalb 10 % | Fronten 25 / 50 / 75 % | RRMSE (Median) |
|---|---|---|---|---|---|
| **Ungesehen gesamt** | **123** | **1,93 %** | **97,6 %** | **92,0 / 94,9 / 96,9 %** | **0,023** |
| davon Test | 93 | 1,96 % | 97,6 % | 92,0 / 94,8 / 96,8 % | 0,024 |
| davon zweiter Datensatz | 30 | 1,86 % | 97,5 % | 92,2 / 95,2 / 97,2 % | 0,015 |

Die Testteile waren während der gesamten Entwicklung versiegelt. Die Teile aus dem zweiten Datensatz stammen von derselben Arbeitsgruppe und wurden erst nach Abschluss der Entwicklung geladen.

Die Füllzeiten stimmen eng mit Moldflow überein: Im Mittel weicht der Löser auf den ungesehenen Teilen um 1,93 % der Gesamtfüllzeit ab. Die Front-Werte wirken strenger, als die Abweichung tatsächlich ist. Schon eine kleine zeitliche Verschiebung der Front senkt die Überdeckung deutlich: Alle Knoten, die zwischen der Front des Lösers und der von Moldflow liegen, zählen als nicht überdeckt, obwohl ihre Füllzeit nur um wenige Hundertstel der Gesamtfüllzeit abweicht. Die Überdeckung ist ein bekanntes Maß (Intersection over Union); für dieses Projekt habe ich sie als zweite Kennzahl auf die Füllung angewendet. Sie soll zeigen, ob der Löser auch das Fließverhalten trifft, also wo die Schmelze zu einem bestimmten Zeitpunkt steht (siehe [Ergebnisse im Detail](#ergebnisse-im-detail)). Einige wenige Teile zeigen größere Abweichungen; sie sind unter [Einzelne Ausreißer](#einzelne-ausreißer) beschrieben.

Auf den 100 Entwicklungsteilen, an denen der Löser abgestimmt wurde, lag die Abweichung bei 1,63 %. Der Abstand von 0,30 Prozentpunkten zu den ungesehenen Teilen deutet darauf hin, dass ein kleiner Teil davon Anpassung an genau diese Teile war.

Zahl und Anteil der Teile, bei denen alle drei Fronten über einer Schwelle liegen:

| Datensatz | Teile | Alle Fronten > 90 % | Alle Fronten > 85 % | Alle Fronten > 80 % |
|---|---|---|---|---|
| **Ungesehen gesamt** | **123** | **92 (74,8 %)** | **110 (89,4 %)** | **116 (94,3 %)** |
| davon Test | 93 | 69 (74,2 %) | 85 (91,4 %) | 88 (94,6 %) |
| davon zweiter Datensatz | 30 | 23 (76,7 %) | 25 (83,3 %) | 28 (93,3 %) |
| Entwicklung (zum Vergleich) | 100 | 84 (84,0 %) | 96 (96,0 %) | 99 (99,0 %) |

Rechenzeit: Im Median etwa 3 bis 4 Minuten pro Teil auf CPU, das längste Teil brauchte 27 Minuten (Laptop, 4 Teile parallel).

## Worum es geht

Beim Spritzguss entscheidet der Weg der Schmelze durch die Form darüber, wo Fließfronten aufeinandertreffen, wo Luft eingeschlossen wird und ob sich das Teil überhaupt vollständig füllt. Berechnet wird das heute mit kommerzieller Simulationssoftware wie Autodesk Moldflow.

Der hier entwickelte FlowSolver berechnet, wann die Schmelze an jedem Punkt des Bauteils ankommt. Dafür braucht er nur das Bauteilnetz, den Anspritzpunkt, die eingestellte Füllzeit und den Umschaltanteil (den Füllgrad, bei dem auf Nachdruck umgeschaltet wird), und er läuft als offener Python-Code ohne Moldflow. Material und Temperaturen sind keine Eingaben, sondern für den einen Betriebspunkt des Datensatzes fest eingestellt.

Als Referenz dienen Moldflow-Simulationen aus einem öffentlichen Datensatz der Universität Augsburg. Für jedes Teil liegt dort die von Moldflow berechnete Füllzeit je Knoten vor. Der Löser sieht diese Werte nie; sie werden nur zum Vergleich verwendet.

## Daten

**Hauptdatensatz:** [Injection Molding Simulations with Artificially Enhanced Warpage](https://zenodo.org/records/17831586) (Zenodo 17831586), 196 Bauteile mit Moldflow-Ergebnissen. Alle Teile haben dasselbe Material (Factor PP GF 30), 270 °C Schmelze- und 45 °C Werkzeugtemperatur. Der Nachdruck ist in diesem Datensatz entfernt. 3 Teile wurden vorab ausgeschlossen, weil ihre tatsächliche Füllzeit mehr als das 1,2-Fache der eingestellten betrug. Die übrigen 193 wurden vor Beginn der Entwicklung zufällig (fester Startwert) aufgeteilt:

- **100 Entwicklungsteile:** an ihnen wurde der Löser entwickelt und abgestimmt
- **93 Testteile:** während der gesamten Entwicklung versiegelt, am Ende einmal gerechnet

**Zweiter Datensatz:** [Injection Molding Simulations](https://zenodo.org/records/18598121) (Zenodo 18598121), ein neuerer Datensatz derselben Arbeitsgruppe mit 624 Teilen, alles neue Geometrien. Zugelassen waren nur Teile mit demselben Material und denselben Temperaturen. Daraus wurden in einer vorab festgelegten Zufallsreihenfolge 30 Teile gezogen und einmal gerechnet.

Anders als im Hauptdatensatz ist hier der Nachdruck mitgerechnet; verglichen wird nur das Füllzeitfeld. Damit das vergleichbar bleibt, gelten zwei Regeln: Umschaltung auf Nachdruck erst bei mindestens 98,5 % Füllung, und die tatsächliche Füllzeit höchstens das 1,2-Fache der eingestellten. Die erste Regel und das Material schlossen vor der Ziehung 23 der 624 Teile aus (22 wegen der Umschaltung, 1 wegen eines anderen Materials), 601 blieben zugelassen. Die zweite Regel wird beim Laden eines Teils geprüft; von den ersten 30 Teilen der Reihenfolge verletzte sie keines, übersprungen wurde also kein Teil. Das Verhältnis tatsächlicher zu eingestellter Füllzeit liegt im Median bei 1,020 (Hauptdatensatz: 1,022).

## Metrik

Alle Kennzahlen vergleichen die Füllzeit von Löser und Moldflow an denselben Knoten. Damit große und kleine Teile vergleichbar sind, wird jede Abweichung durch die Gesamtfüllzeit T des Teils laut Moldflow geteilt.

- **Mittlere Abweichung:** |t_Löser − t_Moldflow| / T, also die Abweichung der Füllzeit an jedem Knoten im Verhältnis zur Gesamtfüllzeit, angegeben in Prozent. Gemittelt wird zuerst über alle Knoten eines Teils, dann über die Teile. Jedes Teil geht gleich stark in die Wertung ein, unabhängig von seiner Knotenzahl.
- **Knoten innerhalb 10 %:** Anteil der Knoten, deren Abweichung höchstens 10 % von T beträgt.
- **Fronten 25 / 50 / 75 %:** Überdeckung der Fließfront zu drei Zeitpunkten (Intersection over Union, auch Jaccard-Index). Verglichen wird, welche Knoten bei 25, 50 und 75 % von T gefüllt sind: Knoten, die beide als gefüllt sehen, geteilt durch alle Knoten, die mindestens einer als gefüllt sieht. 100 % heißt, die Fronten liegen deckungsgleich.
- **Alle Fronten > 90 / 85 / 80 %:** Zahl und Anteil der Teile, bei denen alle drei Fronten über der jeweiligen Schwelle liegen.
- **RRMSE:** Wurzel aus der mittleren quadrierten Abweichung, geteilt durch T. Diese Kennzahl wird zusätzlich berichtet, um eine grobe Einordnung gegenüber Greif et al. (2024) zu ermöglichen, die ebenfalls eine RRMSE berichten. Eine Formel dafür konnte ich in dem Paper nicht finden; eine Umrechnung dort spricht aber dafür, dass sie gleich normiert ist. Weil es andere Teile sind, sind die Werte trotzdem nur bedingt vergleichbar (siehe [Einordnung](#einordnung)).

Die Vergleichsfunktion (`vergleich.py`) wurde zu Beginn festgelegt und danach nicht mehr verändert; jeder Lauf prüft das über eine Prüfsumme.

## Der Keim

Am Anfang stand ein bewusst einfacher Löser, Zelle für Zelle in Handarbeit geschrieben (`Flowsolver_Keim.ipynb`):

1. Jedes Tetraeder hat sechs Kanten. Zusammen bilden sie ein Gitter, das das ganze Bauteil durchzieht, auch quer durchs Innere. Für jede Kante wird ihre Länge bestimmt.
2. Vom Anspritzpunkt aus wird für jeden Knoten der kürzeste Weg durch dieses Gitter berechnet (Dijkstra) – der Fließweg.
3. Das Volumen jedes Tetraeders wird zu gleichen Teilen auf seine vier Eckknoten verteilt.
4. Die Knoten werden nach ihrem Fließweg sortiert und ihre Volumen aufsummiert. Geteilt durch den Volumenstrom (Gesamtvolumen / eingestellte Füllzeit) ergibt das die Zeit, zu der die Schmelze jeden Knoten erreicht.

Der Keim nimmt also an, dass sich die Schmelze gleichmäßig vom Anspritzpunkt ausbreitet. Alles, was danach kam – Viskosität der Schmelze, erstarrende Randschicht, Wanddicke, Kanten, Eintrittszonen – wurde in den folgenden Schleifen auf diesem Gerüst aufgebaut.

## Entwicklung in Schleifen

Die Entwicklung lief in drei Phasen, von enger Führung zu mehr Eigenständigkeit des Modells. Am Anfang war es wichtig, jeden Schritt zu kontrollieren: Ein Fehlschluss, der unbemerkt in die nächste Runde getragen wird, kann die ganze Entwicklung in eine falsche Richtung lenken. Ab einem gewissen Stand zeigte sich, dass das Modell mehr beitragen kann, wenn es selbst analysieren und ausprobieren darf. Der letzte Schritt verband beides.

**Halbautomatische Schleife (Runden 1–9).** In den ersten drei Runden schrieb das Modell Plan und Code in einem Aufruf (Runde 1 und 2: Claude Opus 5.5, ab Runde 3: Claude Fable 5.2). Ab Runde 4 wurden Planung und Umsetzung getrennt: Zwischen den Runden habe ich die Ergebnisse im Austausch mit Claude analysiert, daraus eine Diagnose geschrieben und dem Modell mitgegeben. Es erstellte daraus einen Plan, den ich geprüft habe, und setzte ihn erst dann um. So blieb jede Richtungsentscheidung bei mir. Das Modell bekam außerdem den aktuellen Code, die Messwerte des Lösers (seine Kennzahlen im Vergleich zu Moldflow), in den Runden 1 bis 3 für das erste Teil die Punktwolken der zu früh und zu spät gefüllten Knoten, ab Runde 4 Differenzbilder (in Runde 4 von allen zehn Teilen, ab Runde 5 von den Teilen mit den größten Abweichungen), eine Formelsammlung und das Materialblatt. Übernommen wurde nur, was besser war.

| Stand | gemessen auf | Mittlere Abweichung |
|---|---|---|
| Keim | 10 Teilen | 4,7 % |
| Runde 1 | 1 Teil | 2,5 % (Keim: 4,2 %) |
| Runde 2 | 10 Teilen | 3,0 % |
| Runde 3 | 10 Teilen | 2,5 % |
| Runde 4 | 10 Teilen | 2,3 % |
| Runde 5.1 | 10 Teilen | 2,2 % |
| Runde 5.1 | 50 Teilen | 2,43 % |
| Runde 6.1 | 50 Teilen | 2,29 % |
| Runde 7 | 50 Teilen | 2,21 % |
| Runde 7, ohne Rechenlimit | 50 Teilen | 1,92 % |
| Runde 8 | 50 Teilen | 1,92 % |
| Runde 9 | 50 Teilen | 1,81 % |

Bei näherer Analyse vor Runde 8 zeigte sich, dass bei 40 der 50 Teile das Rechenlimit der Füllsimulation griff: Die Simulation brach vorzeitig ab, die restlichen Knoten wurden nur nach Fließweg geordnet. Bei den meisten Teilen griff das Limit erst nach über 97 % des Volumens, die Fronten bei 25, 50 und 75 % waren davon kaum betroffen. Ohne Limit sank die Abweichung von Runde 7 von 2,21 auf 1,92 %. Ab Runde 8 wurde ohne Limit gemessen, ebenso alle späteren Läufe einschließlich des Tests und des zweiten Datensatzes.

Zur Kontrolle lief Runde 9 auf den übrigen 50 Entwicklungsteilen, die bis dahin nicht verwendet worden waren: 1,68 %. Der Löser hatte sich also nicht auf die ersten 50 Teile eingestellt.

**Automatische Schleife (Runde 10).** Ab hier durfte das Modell selbst forschen. Ein Agent (Fable 5.2) arbeitete in einer Sandbox an 5 schwachen und 8 guten Teilen: analysieren, Code ändern, mit der festen Messfunktion messen. Eine Änderung wurde nur übernommen, wenn die schwachen Teile besser wurden und kein gutes Teil um mehr als 0,2 Prozentpunkte schlechter. Das hielt den Agenten vorsichtig: Jede Verbesserung musste auch auf den guten Teilen halten. Alle vier Iterationen wurden übernommen, die schwachen Teile sanken schrittweise von 3,62 auf 2,99 %.

Der fünfte und letzte Aufruf verband beide Arbeitsweisen. Ich habe die verbliebenen Schwächen selbst analysiert, im Austausch mit Claude und mit Versuchen in einer Sandbox, und dabei viele Ansätze ausgeschlossen. Daraus entstand ein gezielter Auftrag, enger gefasst als die Pläne der halbautomatischen Schleife, aber mit Freiraum zum Erkunden: die letzte verbliebene Front, die auf den ersten 50 Entwicklungsteilen noch unter 80 % lag, über 80 % zu heben. Sie stieg von 75,7 auf 82,3 %, die schwachen Teile lagen danach bei 2,90 %.

Auf allen 100 Entwicklungsteilen erreichte Runde 10 eine mittlere Abweichung von 1,63 %, gegenüber Runde 9 bei 52 Teilen besser, 44 gleich und 4 schlechter. Die an 13 Teilen erarbeiteten Änderungen verbessern das Ergebnis also auch auf den übrigen Entwicklungsteilen oder lassen es unverändert, mit vier Ausnahmen.

**Endlauf.** Der Löser aus Runde 10 wurde per Prüfsumme eingefroren und einmal auf den 93 Testteilen und den 30 Teilen aus dem zweiten Datensatz gerechnet.

## Der Löser

Der Löser ist eine einzige Funktion, `solver(punkte, tetras, anspritz, t_vorgabe, umschalt_anteil)`. Sie gibt für jeden Knoten die Füllzeit zurück. Ihr Code ist in den beschriebenen Schleifen entstanden, erst halbautomatisch, zuletzt agentisch: Das Modell hat ihn Runde für Runde geschrieben und erweitert, und übernommen wurde nur, was in der Messung besser war. Die Bausteine 1 bis 3 bin ich in ihren Kernzeilen Zeile für Zeile durchgegangen. Die Bausteine 4 bis 9 habe ich mir vom Modell anhand des Codes erklären lassen und in ihrer Physik nachvollzogen; den Code dazu habe ich gesichtet, aber nicht Zeile für Zeile geprüft. Ob der Löser richtig rechnet, zeigt nicht die Lektüre, sondern die Messung auf den ungesehenen Teilen.

**1. Geometrie.** Das Volumen jedes Tetraeders wird zu gleichen Teilen auf seine vier Knoten verteilt. Der Volumenstrom am Anspritzpunkt ist das Gesamtvolumen geteilt durch die eingestellte Füllzeit.

**2. Wanddicke.** Die Wanddicke ist keine Eingabe. Der Löser bestimmt sie aus dem Netz, über die größte Kugel, die an einer Stelle ins Bauteil passt (`_dicke_knoten`, `_dicke_felder`).

**3. Fließgesetz.** Zwischen zwei Wänden fließt die Schmelze wie in einem Spalt (Hele-Shaw): Der Spalt leitet umso besser, je größer die dritte Potenz seiner freien Dicke `hf` (Wanddicke abzüglich der Randschicht aus Baustein 5) und je kleiner die Zähigkeit ist. Weil das Tetraedernetz die Wanddicke selbst abbildet, wird dieser Wert durch die volle Wanddicke `h_e` geteilt und so auf den Querschnitt verteilt. Kernzeile:

```python
kel = hf ** 3 / (12.0 * eta_e * h_e) * corr * form_e
```

Die Faktoren `corr` und `form_e` berücksichtigen, dass die Schmelze an allen Wänden haftet, auch an den Seitenwänden schmaler Rippen. Dafür wird einmal ein Geschwindigkeitsprofil über den Querschnitt gelöst (Poisson-Gleichung).

**4. Zähigkeit.** Die Zähigkeit folgt dem Cross-WLF-Modell mit den Werten aus dem Materialblatt: Die Schmelze wird dünnflüssiger, je stärker sie geschert wird und je wärmer sie ist (`_eta_T`). Die Scherrate ergibt sich aus dem Druckgefälle.

**5. Temperatur und Randschicht.** Für jeden Knoten wird mitgeführt, wie lange die Schmelze schon unterwegs ist. Daraus folgen die Abkühlung an der Wand (im Datensatz einheitlich und im Code fest: Schmelze 270 °C, Werkzeug 45 °C) und die Erwärmung durch Scherung. An der Wand bildet sich eine zähe bis erstarrte Schicht, die den freien Spalt verengt.

**6. Füllsimulation.** In jedem Schritt wird aus den Leitfähigkeiten ein Gleichungssystem für den Druck an allen gefüllten Knoten gelöst (`_pcg`); an der Front ist der Druck null. Aus dem Druckfeld folgt, wie viel Schmelze an jedem Frontknoten ankommt. Ein Volumenpaket von etwa 0,4 % des Bauteils wird in diesem Verhältnis verteilt. Ist das Volumen eines Knotens erreicht, gilt er als gefüllt und erhält seine Zeit; der Überschuss geht an die Nachbarn. Danach werden Zähigkeit und Temperatur für den nächsten Schritt aktualisiert.

**7. Sonderfälle der Geometrie.** Wo die Spaltformel nicht ausreicht, wird die Leitfähigkeit korrigiert:

- **Eintrittszonen:** richtungsabhängige Leitfähigkeit am Anspritzpunkt und an Mündungen (`_zonen`)
- **Stufen:** Übergänge zwischen dünnen und dicken Bereichen (`_stufen_faktor`)
- **Strang am Anspritzpunkt:** Sitzt der Anspritzpunkt in einem dicken Bereich, wird eine eiförmige Wolke vorab gefüllt (`_strang`)
- **Freier Strang:** Hinter einer Erweiterung behält die Schmelze Richtung und Breite der Zuströmung
- **Eintrittsverlust:** Hinter einer Erweiterung weitet sich der Strom erst allmählich auf
- **Quellströmung in der Masse:** Am Anspritzpunkt füllt sich zuerst der Kern einer dicken Masse, die wandnahen Ränder später

**8. Quellströmung über die Dicke.** Die Simulation liefert die mittlere Front über die Wanddicke. Weil die Schmelze an der Wand haftet, ist die Front gewölbt: Der Kern ist früher gefüllt, die Wand später. Die Knotenzeiten werden entsprechend verschoben, an konvexen Kanten um einen zusätzlichen Rückstand.

**9. Umrechnung in Zeit.** Die Simulation rechnet mit festem Volumenstrom, sodass das Bauteil genau nach der eingestellten Füllzeit voll wäre. Tatsächlich dauert es länger, weil die Schmelze abkühlt und verdichtet wird und deshalb mehr Material hineinpasst. Der Löser schätzt diese Verdichtung aus dem erstarrten Anteil (Tabelle aus dem Materialblatt) und streckt alle Zeiten entsprechend. Nach dem Umschaltpunkt läuft die Füllung langsamer; das Verhältnis dafür stammt aus den Mittelwerten der Entwicklungsteile.

Die Korrekturen für besondere Geometrien sind durchweg physikalisch begründet. Ein Teil der Konstanten ist hergeleitet (z. B. aus der Schlitzströmung oder der Stokes-Strömung einer Punktquelle). Wo sich eine Größe nicht sauber herleiten ließ, wurde sie je nach Runde vom Modell oder vom Agenten an Entwicklungsteilen eingestellt; diese Stellen sind im Code als empirisch gekennzeichnet. Der Löser ist damit halbempirisch.

Zwei Konstanten des freien Strangs wurden an einem einzelnen Teil eingestellt. Weil die Korrektur physikalisch begründet ist, war die Annahme, dass sie bei ähnlichen Geometrien ähnlich wirkt und an anderen Teilen keinen Schaden anrichtet. Geprüft wurde das, bevor der Löser die ungesehenen Teile zu sehen bekam: mit dem Vergleich von Runde 10 und Runde 9 auf allen 100 Entwicklungsteilen aus dem Kapitel [Entwicklung in Schleifen](#entwicklung-in-schleifen) (52 Teile besser, 44 gleich, 4 schlechter). Erst danach folgte der Test.

## Leitplanken

Damit die Ergebnisse belastbar sind, galten von Anfang an feste Regeln. Den technischen Teil davon setzt der Harness um: die feste Messfunktion, die Prüfung des Löser-Codes und der Ablauf, in dem jeder Löser gemessen wird.

- **Versiegelte Testteile:** Die 93 Testteile wurden während der Entwicklung nie gerechnet, angesehen oder einem Modell gezeigt. Die Teile aus dem zweiten Datensatz wurden erst nach Abschluss der Entwicklung geladen, in einer vorab festgelegten Zufallsreihenfolge.
- **Eingefrorene Messung:** `vergleich.py` blieb seit Beginn unverändert; jeder Lauf prüft das über eine Prüfsumme. Vor dem Endlauf wurde auch der Löser per Prüfsumme eingefroren.
- **Löser ohne Datenzugriff:** Der Löser bekommt nur Netz, Anspritzpunkt, eingestellte Füllzeit und Umschaltanteil. Er darf keine Dateien lesen und nur numpy, scipy und die Standardmodule math, heapq und collections verwenden; teilbezogene Korrekturfaktoren sind verboten. Während der Entwicklung wurde das über eine Wortliste geprüft. Diese Prüfung hatte eine Lücke, die erst beim Code-Review aufgefallen ist. Sie wurde danach geschlossen und die Messungen im gesicherten Ablauf nachgeprüft. Dabei zeigte sich, dass die Lücke auch in den ursprünglichen Läufen nicht benutzt wurde (siehe [Nachprüfung](#nachprüfung)).
- **Halbautomatische Schleife – keine Füllzeiten je Knoten:** Das Modell bekam aus Moldflow nur abgeleitete Informationen. Was genau, hing davon ab, an wie vielen Teilen gerade gemessen wurde:
  - **Runden 1 bis 3, ein bis zehn Teile:** Gemessen wurde zuerst an einem Teil (00010765). Dafür bekam das Modell die Kennzahlen und die Punktwolken der Knoten, die der Löser zum jeweiligen Vergleichszeitpunkt zu früh oder zu spät gefüllt hatte. Ab Runde 2 kamen neun weitere Teile dazu. Für diese gab es nur die Kennzahlen, weil die Punktwolken dieser neun Teile die Eingabe um über 20.000 Zeilen vergrößert hätten.
  - **Runden 4 bis 7, zehn, ab Runde 6 50 Teile:** Das Modell bekam die Kennzahlen je Teil, die Diagnosen aus der Analyse im Chat und Differenzbilder, also Bilder des Teils bei 25, 50 und 75 % der Füllzeit mit Löser, Moldflow und deren Unterschied nebeneinander. In Runde 4 zeigten die Bilder alle zehn Teile, ab Runde 5 nur noch die Teile mit den größten Abweichungen.
  - **Runden 8 und 9, 50 Teile:** Der Plan entstand im Chat. Seine Befunde enthielten für zwei Teile (00010777 und 00010865) gemittelte Moldflow-Füllzeiten an ausgewählten Stellen am Anspritzpunkt.

  Die Füllzeiten je Knoten sah das Modell in keiner Runde. Es sollte Bereiche und Tendenzen erkennen, also wo und an welcher Geometrie der Löser voraus oder hinterher ist. Dafür brauchte es nicht jeden einzelnen Knoten, und die Eingabe blieb kleiner. Für die Analyse im Chat lagen die Füllzeiten je Knoten dagegen vor, anfangs für alle zehn Teile, später für die Teile mit den größten Abweichungen.
- **Automatische Schleife und letzter Aufruf – mit Füllzeiten:** Für eine genauere Analyse der verbliebenen Schwächen hatte der Agent direkten Zugriff auf die 13 Teile, an denen er arbeitete, einschließlich ihrer Moldflow-Füllzeiten. Das ist unbedenklich, weil der Test und die Rechnung auf dem zweiten Datensatz auf Teilen erfolgen, die nie in die Entwicklung eingeflossen sind.
- **Feste Annahmeregel:** In der automatischen Schleife entschied eine vorher festgelegte Regel, ob eine Änderung übernommen wird, nicht das Modell. In der halbautomatischen Schleife habe ich anhand der Messung entschieden.
- **Protokoll:** Jeder Versuch in den Notebooks wurde mit Code, Messung und Entscheidung festgehalten, auch die verworfenen. Die Analyse im Austausch mit Claude vor dem letzten Aufruf diente der Vorbereitung und ist nicht im Einzelnen protokolliert; ihre Befunde gingen als Text in den Aufruf ein.
- **Keine eigenen Moldflow-Daten:** Alle Referenzdaten stammen aus den öffentlichen Datensätzen auf Zenodo; selbst erzeugte Moldflow-Simulationen sind nach den Nutzungsbedingungen von Autodesk für diesen Zweck nicht erlaubt.

## Nachprüfung

Beim Code-Review vor der Veröffentlichung fiel eine Lücke im Harness auf, in der Prüfung des Löser-Codes. Sie wurde geschlossen, und die Ergebnisse wurden danach im gesicherten Ablauf nachgeprüft.

Der Löser-Code aus beiden Schleifen, der halbautomatischen und der automatischen, wurde schon während der Entwicklung vor jedem Entwicklungstest von verschiedenen Sprachmodellen gesichtet. Ein Dateizugriff ist dabei in keinem Stand aufgefallen. Diese Sichtung ist in den Notebooks nicht protokolliert; den Nachweis liefert deshalb die Nachprüfung unten.

**Die Lücke.** Vor jeder Messung wurde der Code des Lösers nur als Text geprüft: gegen eine Wortliste und, an den Import-Zeilen, gegen eine Liste erlaubter Module. Auf der Wortliste fehlten die Lesefunktionen von numpy (`np.load`, `np.fromfile`, `np.loadtxt`). Doch auch eine vollständige Wortliste hätte nicht gereicht, weil sie nur nach festen Zeichenfolgen sucht. Derselbe Zugriff lässt sich auf Umwegen schreiben, in denen keine davon im Code steht, etwa wenn der Name der Lesefunktion erst beim Ausführen aus Teilen zusammengesetzt wird. Offen war die Lücke theoretisch in allen Läufen, auch im Test. Am einfachsten zu nutzen gewesen wäre sie in der automatischen Schleife. Dort wurde der Löser in der Sandbox des Agenten gemessen, in der auch die Moldflow-Füllzeiten der 13 Teile als Dateien lagen, weil der Agent sie für seine Analysen brauchte. Ein Löser hätte sie lesen können, ohne dass die Prüfung es gemeldet hätte.

**Die Sicherung.** Der Harness hat seitdem drei Sicherungen:

- **Prüfung am Syntaxbaum:** Der Code wird nicht mehr nur als Text durchsucht, sondern in seiner Struktur gelesen (Python-Modul `ast`). Geprüft wird, welche Module importiert werden, welche Namen im Code vorkommen und auf welche Attribute zugegriffen wird (z. B. `load` in `np.load`). So werden auch andere Schreibweisen desselben Zugriffs erkannt, etwa `from numpy import load` statt `np.load`.
- **Wächter im Prozess:** Im Prozess des Lösers sperrt ein Audit-Hook (`sys.addaudithook`) das Starten anderer Programme und jeden Dateizugriff außer dem Laden der Python-Bibliotheken und dem Schreiben des Ergebnisses. Jeder gesperrte Versuch wird gezählt, auch wenn der Löser die Sperre selbst abfängt.
- **Leerer Ordner:** Der Löser läuft in einem eigenen temporären Ordner, in dem nur seine Eingaben liegen.

Der Wächter ist keine Isolation auf Betriebssystemebene, wie sie ein Container oder eine virtuelle Maschine bietet. Sein Zweck ist enger: zusammen mit den beiden anderen Sicherungen zu verhindern, dass ein Löser die Referenz liest. Dass die Sicherungen dafür greifen, prüft vor jedem Lauf ein Selbsttest: Probe-Löser, die absichtlich auf verschiedenen Wegen eine Datei zu lesen versuchen, werden von der Prüfung am Syntaxbaum und vom Wächter jeweils für sich allein abgewiesen.

**Was nachgeprüft wurde.**

- **Runden 1 bis 9:** Alle 11 gespeicherten Löser (die Runden 1 bis 9 und die Zwischenstände 5.1 und 6.1) wurden mit der neuen Prüfung untersucht: kein Fund.
- **Automatische Schleife:** Jeder Stand, dessen Messung gezählt hat (Runde 9 als Ausgangspunkt, die vier Iterationen und der letzte Aufruf von Runde 10), wurde geprüft und auf den 13 Teilen im gesicherten Ablauf neu gerechnet: 78 Läufe, kein Fund, kein gesperrter Zugriff. Die Füllzeiten je Knoten sind dieselben wie in der Schleife.
- **Endlauf:** Der eingefrorene Löser wurde im gesicherten Ablauf noch einmal auf den 93 Testteilen, den 30 Teilen aus dem zweiten Datensatz und den 100 Entwicklungsteilen gerechnet: 223 Läufe, kein gesperrter Zugriff. Gegenüber dem ersten Lauf (1. Dezember) weicht die Füllzeit an keinem Knoten um mehr als 0,00001 % der Füllzeit des Teils ab; das ist die Genauigkeit, mit der der erste Lauf gespeichert wurde. Die Ergebnistabellen oben stammen aus dem gesicherten Lauf.

**Was das zeigt.** Kein Stand des Lösers hat die Lücke benutzt, auch keiner der Stände, die der Agent in der automatischen Schleife geschrieben hat. Mit den nachträglich eingebauten Sicherungen laufen alle Messungen genauso ab wie ursprünglich und liefern dieselben Ergebnisse. Während der Entwicklung waren die Sicherungen nicht aktiv; sie wurden danach eingebaut. Die ursprünglichen Notebook-Zellen sind unverändert, Sicherung und Nachprüfung stehen als Nachtrag darunter.

## Ergebnisse im Detail

Alle Zahlen stammen aus dem gesicherten Lauf (siehe [Nachprüfung](#nachprüfung)). Referenz ist wie überall die Moldflow-Simulation des jeweiligen Teils.

Die wichtigste Kennzahl ist die mittlere Abweichung. Sie entsteht in zwei Schritten: Zuerst wird für jedes Teil die Abweichung der Füllzeit von Moldflow (in Prozent der Gesamtfüllzeit des Teils) über alle seine Knoten gemittelt, sodass jedes Teil einen eigenen Wert erhält. Diese Werte werden anschließend über alle Teile gemittelt. Für die 123 ungesehenen Teile ergibt diese Kennzahl 1,93 %. Die Tabelle zeigt, wie sich die 123 Einzelwerte um diesen Mittelwert verteilen.

| Größe | Wert |
|---|---|
| **Mittelwert über alle 123 Teile (Hauptkennzahl)** | **1,93 %** |
| Median | 1,64 % |
| Mittlere Hälfte der Teile | 0,99 bis 2,10 % |
| Teile unter 3 % | 107 von 123 |
| Teile ab 5 % | 5 von 123 |
| Größte mittlere Abweichung eines Teils | 9,50 % |

Der Median ist der Wert des Teils, das in der Mitte steht, wenn man alle 123 nach ihrer Abweichung sortiert: Die eine Hälfte der Teile ist besser als 1,64 %, die andere schlechter. Lässt man das beste und das schlechteste Viertel weg, liegen die übrigen Teile zwischen 0,99 und 2,10 %. Dass der Mittelwert über dem Median liegt, kommt von wenigen Teilen mit großer Abweichung: Fünf Teile liegen bei 5 % oder mehr, vier davon über 8 %.

**Fronten.** Neben der mittleren Abweichung habe ich für dieses Projekt eine zweite Kennzahl gewählt, die Überdeckung der Fließfront. Das Maß selbst ist bekannt (Intersection over Union, auch Jaccard-Index); hier wird es auf die gefüllten Knoten zu drei Zeitpunkten angewendet und um Voraus und Hinterher ergänzt. Mich hat interessiert, ob der Löser nicht nur die Füllzeit im Mittel trifft, sondern auch das Füllbild: wo die Schmelze zu einem bestimmten Zeitpunkt steht, wie bei einer Füllstudie in der Praxis. Dazu wird zu drei Zeitpunkten (25, 50 und 75 % der Füllzeit) verglichen, welche Knoten bei Moldflow und welche beim Löser schon gefüllt sind. Daraus ergeben sich drei Werte:

- **Überdeckung:** Knoten, die bei beiden gefüllt sind, geteilt durch alle Knoten, die bei mindestens einem gefüllt sind.
- **Voraus:** Knoten, die nur der Löser schon gefüllt hat, geteilt durch alle Knoten, die Moldflow zu diesem Zeitpunkt gefüllt hat.
- **Hinterher:** Knoten, die nur Moldflow schon gefüllt hat, geteilt durch alle Knoten, die Moldflow zu diesem Zeitpunkt gefüllt hat.

Die Tabelle zeigt die Mittelwerte über die 123 ungesehenen Teile. Die letzten drei Spalten zählen je Zeitpunkt die Teile, deren Überdeckung unter 90, 85 und 80 % liegt.

| Zeitpunkt | Überdeckung | Voraus | Hinterher | Teile < 90 % | Teile < 85 % | Teile < 80 % |
|---|---|---|---|---|---|---|
| 25 % | 92,0 % | 4,8 % | 3,9 % | 28 | 11 | 6 |
| 50 % | 94,9 % | 2,9 % | 2,5 % | 13 | 7 | 2 |
| 75 % | 96,9 % | 1,8 % | 1,4 % | 5 | 0 | 0 |

Die Abweichungen sind früh in der Füllung am größten und nehmen bis 75 % ab. Sieben Teile liegen an mindestens einem Zeitpunkt unter 80 %; die auffälligsten sind unter [Einzelne Ausreißer](#einzelne-ausreißer) beschrieben.

Voraus und Hinterher gehören zusammen. Der Volumenstrom ist fest vorgegeben, deshalb ist zu jedem Zeitpunkt beim Löser und bei Moldflow praktisch gleich viel Volumen im Teil. Der Löser kann insgesamt nicht voraus oder hinterher sein, er kann die Schmelze nur anders verteilen: Was er an einer Stelle zu früh füllt, fehlt ihm an einer anderen. Hätten alle Knoten gleich viel Volumen, wären Voraus und Hinterher deshalb immer gleich groß. Dass sie sich unterscheiden, liegt daran, dass die Kennzahl Knoten zählt und nicht Volumen. Füllt der Löser an einer Stelle viele kleine Knoten zu früh, kann ihm dasselbe Volumen an einer anderen Stelle in wenigen großen Knoten fehlen. Zum Beispiel stehen 100 Knoten mit je 1 mm³ voraus 20 Knoten mit je 5 mm³ hinterher gegenüber. Das Volumen ist auf beiden Seiten gleich, 100 mm³, gezählt werden aber 100 Knoten voraus und nur 20 hinterher.

Die Überdeckung ist eine strenge Kennzahl. Sie misst, wie genau das Füllbild zu einem Zeitpunkt getroffen ist, und nicht, um wie viel die Füllzeit abweicht. Für jeden Knoten zählt nur, ob er zum Vergleichszeitpunkt gefüllt ist: Ein Knoten, den der Löser um 0,1 % der Füllzeit zu früh füllt, zählt genauso wie einer, den er um 10 % zu früh füllt. 85 % Überdeckung bedeuten deshalb nicht 15 % Abweichung in der Füllzeit. Die 24 Teile, deren schwächste Front zwischen 80 und 90 % liegt, haben im Mittel eine mittlere Abweichung von 2,82 %.

**Entwicklungsteile im Vergleich.** Die 100 Entwicklungsteile sind die Teile, an denen der Löser entwickelt wurde. Die Tabelle stellt ihren Endstand (Runde 10) neben den der 123 ungesehenen Teile, mit denselben Größen wie oben.

| Größe | Entwicklung (100 Teile) | Ungesehen (123 Teile) |
|---|---|---|
| Mittlere Abweichung (Mittelwert über die Teile) | 1,63 % | 1,93 % |
| Median | 1,18 % | 1,64 % |
| Teile unter 3 % | 90 von 100 (90 %) | 107 von 123 (87 %) |
| Teile ab 5 % | 1 von 100 (1 %) | 5 von 123 (4 %) |
| Größte mittlere Abweichung eines Teils | 11,28 % | 9,50 % |
| Überdeckung bei 25 / 50 / 75 % | 93,9 / 95,7 / 97,3 % | 92,0 / 94,9 / 96,9 % |

Der Löser generalisiert gut auf ungesehene Teile: Die Ergebnisse liegen nah an denen der Entwicklungsteile. Die mittlere Abweichung ist nur um 0,30 Prozentpunkte höher, die Überdeckung um 1,9 / 0,8 / 0,4 Punkte niedriger, am deutlichsten bei der frühen Front. Das Entwicklungsteil mit 11,28 % (00010094) ist ein Einzelfall: Es ist das einzige der 100 mit einer Überdeckung unter 80 %.

**Visualisierung.** Die folgenden Bilder zeigen 19 weitere der 100 Entwicklungsteile mit dem Löser aus Runde 10. Links steht die Füllung laut Moldflow, in der Mitte die des Lösers, beide in Prozent der Füllzeit. Rechts ist der Unterschied in Punkten der Füllzeit zu sehen: Blau füllt der Löser früher, rot später. Die Werte in der Kopfzeile stammen aus dem gesicherten Lauf.

![Teil 00010042: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010042.png)

![Teil 00010045: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010045.png)

![Teil 00010089: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010089.png)

![Teil 00010091: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010091.png)

![Teil 00010098: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010098.png)

![Teil 00010118: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010118.png)

![Teil 00010160: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010160.png)

![Teil 00010183: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010183.png)

![Teil 00010258: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010258.png)

![Teil 00010352: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010352.png)

![Teil 00010416: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010416.png)

![Teil 00010432: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010432.png)

![Teil 00010464: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010464.png)

![Teil 00010749: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010749.png)

![Teil 00010788: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010788.png)

![Teil 00010806: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010806.png)

![Teil 00010873: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010873.png)

![Teil 00010883: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010883.png)

![Teil 00010944: Füllbild von Moldflow, Füllbild des FlowSolvers und Unterschied der beiden](bilder/teil_00010944.png)

## Einzelne Ausreißer

Sechs Teile weichen im Mittel um 5 % oder mehr ab: fünf der 123 ungesehenen Teile und ein Entwicklungsteil. Bei ihnen zeigt sich ein Muster: Der Fließweg vom Anspritzpunkt aus ist kaum länger als die Wanddicke. Die Schmelze läuft nicht durch einen Spalt, sondern in eine Masse, die fast so dick ist wie der Weg lang.

Messen lässt sich das am Anteil des Volumens, der nah am Anspritzpunkt liegt: näher als zwei Wanddicken, gemessen an der jeweiligen Stelle.

| Teil | Datensatz | Mittlere Abweichung | Form | Volumenanteil nah am Anspritzpunkt |
|---|---|---|---|---|
| 00010094 | Entwicklung | 11,28 % | Scheibe auf massivem Stiel | 67 % |
| 00000995 | zweiter Datensatz | 9,50 % | massive Kugel, 6 mm | 100 % |
| 00010646 | Test | 8,64 % | massiver Zylinder auf Flansch | 65 % |
| 00010838 | Test | 8,09 % | Flaschenform mit massivem Mittelteil | 64 % |
| 00010056 | Test | 8,06 % | massiver Vollkörper | 85 % |
| 00010801 | Test | 5,29 % | Kopf mit massivem Boden auf Stiel | 69 % |

Bei den sechs Ausreißern liegen 64 bis 100 % des Volumens nah am Anspritzpunkt. Zum Vergleich: Von den übrigen 217 Teilen kommt keines über 56 %, vier von fünf liegen unter 20 %. Dicke allein ist nicht der Grund: 00010703 hat 10 mm Material am Anspritzpunkt und weicht um 0,72 % ab, 00010912 hat 19 mm und weicht um 3,20 % ab. Beide haben einen langen Fließweg.

![Teil 00010646: Wanddicke und Unterschied zu Moldflow bei 25, 50 und 75 % der Füllzeit](bilder/ausreisser_00010646.png)

In allen sechs Teilen läuft Moldflow im Kern der Masse voraus, während der Löser trotz der Korrektur für die Quellströmung (siehe [Der Löser](#der-löser)) zuerst die wandnahen Bereiche füllt. Meine Hypothese dazu: Die Leitfähigkeit im Löser beruht im Kern auf der Spaltströmung, und die setzt einen Fließweg voraus, der lang gegen die Wanddicke ist. Diesen Teilen fehlt er. Geprüft ist das nicht. Dafür müsste man den Löser für solche Teile auf eine volle dreidimensionale Strömungsrechnung umstellen und erneut messen.

Alle sechs Ausreißer haben mindestens eine Front unter 80 %. Unter den ungesehenen Teilen gilt das außerdem für zwei Teile mit nur 3,1 und 3,6 % mittlerer Abweichung (00010782 und 00000031). Zusammen mit den fünf ungesehenen Ausreißern sind das die sieben Teile aus [Ergebnisse im Detail](#ergebnisse-im-detail).

## Einordnung

Dieses Projekt ist ein Machbarkeitsnachweis. Es zeigt, dass sich ein physikalischer Füllrechner in Schleifen mit einem Sprachmodell entwickeln lässt, erst eng geführt, dann agentisch, und dass sich das Ergebnis an Teilen messen lässt, die während der Entwicklung nie verwendet wurden. Im Mittelpunkt steht der Weg dorthin: feste Messung, versiegelte Testteile, nachprüfbare Schritte.

Der Löser ist kein Ersatz für Moldflow. Moldflow ist hier die Referenz, an der gemessen wird, und der Löser deckt nur die Füllzeit ab, für ein Material und einen Betriebspunkt (siehe [Grenzen](#grenzen)).

Die Referenzdaten stammen aus öffentlichen Datensätzen der Universität Augsburg. Sie enthalten Geometrien aus dem ABC-Datensatz mit den Ergebnissen einer Spritzgusssimulation. Die Gruppe dort verfolgt einen anderen Ansatz: Greif, Lechner und Meyer (2024) sagen Füllzustand, Kühlzeit, Schwindung und Faserorientierung mit einem gelernten Modell vorher, deutlich schneller als eine Simulation. Dieses Projekt steht dazu nicht in Konkurrenz. Ohne diese Daten wäre es nicht möglich gewesen.

Nur zur Orientierung, wie die Genauigkeit einzuordnen ist: Für die Füllzeit berichten Greif et al. auf ihren Testgeometrien einen RRMSE-Median von etwa 0,034. Der Löser hier liegt auf den 123 ungesehenen Teilen bei 0,023. Direkt vergleichbar ist das nicht, weil es andere Teile sind. Eine Formel für die RRMSE der Füllzeit konnte ich in der Arbeit nicht finden. Die hier verwendete Normierung auf die Gesamtfüllzeit erscheint mir aber plausibel: Die Autoren geben den Fehler einer anderen Arbeit (Uglov et al.: 0,357 s bei rund 9 s Gesamtfüllzeit) selbst als RRMSE von 0,04 an, und 0,357 geteilt durch 9 ergibt genau das.

Greif, J., Lechner, P., Meyer, N. (2024): Fast approximation of fiber reinforced injection molding processes using eikonal equations and machine learning. Composites Part A 185, 108340. https://doi.org/10.1016/j.compositesa.2024.108340

## Grenzen

Der enge Rahmen dieses Projekts ist im Datensatz begründet. Die öffentlichen Daten decken ein Material, einen Satz Temperaturen und Teile mit je einem Anspritzpunkt ab. Was dort nicht vorkommt, konnte weder entwickelt noch geprüft werden.

- **Ein Material.** Alle verwendeten Teile sind mit PP GF 30 simuliert. Zähigkeit und Verdichtung im Löser sind auf dieses Material eingestellt, ebenso die an den Entwicklungsteilen eingestellten Konstanten (siehe [Der Löser](#der-löser)). Für andere Kunststoffe ist nichts gezeigt. Vom Aufbau her ließe sich das ändern: Die Materialwerte (Cross-WLF-Parameter, Wärmewerte) stehen als Konstanten am Anfang des Codes und könnten je Material als Eingabe umgeschaltet werden. Prüfen ließe sich das erst mit Daten zu weiteren Materialien; vermutlich müssten dann auch die eingestellten Konstanten neu abgestimmt werden.
- **Ein Betriebspunkt.** Schmelze 270 °C, Werkzeug 45 °C, im Code fest. Wie der Löser auf andere Temperaturen reagiert, ist nicht untersucht.
- **Ein Anspritzpunkt je Teil.** Jede Geometrie im Datensatz hat genau einen, zufällig gewählten Anspritzpunkt an der Oberfläche. Mehrere Anspritzpunkte und Angusssysteme kommen nicht vor.
- **Nur die Füllzeit.** Der Löser berechnet, wann die Schmelze jeden Knoten erreicht, und nur das ist geprüft. Nachdruck, Kühlung, Faserorientierung und Verzug berechnet er nicht.
- **Die Referenz ist eine Simulation.** Gemessen wird gegen Moldflow, nicht gegen Messungen an echten Teilen. Der Löser kann höchstens so richtig sein wie seine Referenz.

Für einen Machbarkeitsnachweis reicht dieser Rahmen. Den Löser für einen einzigen Betriebspunkt weiter auszubauen, lohnt sich aus meiner Sicht nicht; an dieser Stelle habe ich das Projekt deshalb vorerst abgeschlossen. Mit Daten zu weiteren Materialien und Betriebspunkten ließe es sich fortsetzen.

## Erkenntnisse

**Der Ansatz ist vielversprechend.** Ein Sprachmodell kann, eng geführt und an einer festen Messung geprüft, einen physikalischen Vorgang näherungsweise in Code abbilden. Der so entstandene Löser weicht auf 123 ungesehenen Teilen im Mittel um 1,93 % der Gesamtfüllzeit von Moldflow ab. Das gilt unter der Annahme, dass die Referenz, die Moldflow-Simulation, selbst nah an der Wirklichkeit liegt, und in dem engen Rahmen, den der Datensatz vorgibt (siehe [Grenzen](#grenzen)).

**Der Löser generalisiert gut.** Auf den ungesehenen Teilen liegt die mittlere Abweichung bei 1,93 %, auf den Entwicklungsteilen bei 1,63 %. Ein kleiner Rest der Abstimmung (0,30 Prozentpunkte) scheint demnach nur auf die Teile zu passen, an denen entwickelt wurde. Im Gesamtbild überträgt sich das Ergebnis aber gut auf neue Geometrien, für den einen Betriebspunkt, den der Datensatz abdeckt.

**Kein Wurf, sondern viele Schritte.** Die mittlere Abweichung sank über neun Runden von 4,7 % (Keim, gemessen an 10 Teilen) auf 1,81 % (Runde 9, an 50 Teilen). In der automatischen Schleife sank sie auf den fünf schwachen Teilen über vier Iterationen von 3,62 auf 2,99 %. Jeder Schritt wurde gemessen und nur übernommen, wenn er besser war. Das Modell löst so eine Aufgabe nicht in einem Aufruf; es braucht eine feste Messung, und es kommt weiter, wenn die Richtung an einzelnen Stellen von außen mitbestimmt wird.

**Breite und enge Aufträge.** Die vier Iterationen der automatischen Schleife hatten einen breiten Auftrag: die Ursache für die schwachen Geometrien finden und allgemein beheben. Der Agent bekam dazu meine Befunde und machte eigene Analysen. Der letzte Aufruf war enger: ein einziges Ziel an einem Teil, dazu die Wege, die ich vorher schon ausgeschlossen hatte, und Freiraum für den Rest. Er hob die letzte Front, die auf den ersten 50 Entwicklungsteilen noch unter 80 % lag, von 75,7 auf 82,3 %. Der breite Auftrag brachte die Verbesserung in der Fläche, der enge löste das eine Problem, das danach noch übrig war.

**Die Absicherung des Harness.** Der Harness soll sicherstellen, dass der Löser die Referenz nicht lesen kann; davon hängt ab, ob die Messung etwas aussagt. Bestandene Prüfungen, unauffällige Sichtungen des Codes und plausible Ergebnisse zeigen aber nicht, ob diese Absicherung lückenlos ist. Die Lücke in der Code-Prüfung fiel erst beim Code-Review vor der Veröffentlichung auf; benutzt worden war sie nachweislich nicht (siehe [Nachprüfung](#nachprüfung)). Meine Lehre daraus: Die Teile eines Harness, von denen die Aussagekraft der Messung abhängt, brauchen eine eigene, gezielte Prüfung, bevor der erste Lauf zählt. Sie gehören Zeile für Zeile gelesen und mit Tests geprüft, die absichtlich dagegen verstoßen. Für dieses Projekt wurde das nachgeholt.

## Reproduzieren

Wiederholen lassen sich die Messungen, nicht die Schleifen selbst. Der eingefrorene Löser rechnet bei gleichen Eingaben dieselben Füllzeiten, und der Test und die Nachprüfung laufen ohne API-Schlüssel. Die Schleifen haben ein Sprachmodell aufgerufen, dessen Antworten bei jedem Lauf anders ausfallen. Dafür liegen ihre Antworten, Änderungen und Messungen bei.

**Voraussetzungen.** Python mit den Paketen aus `requirements.txt` (numpy, scipy, pandas, meshio; anthropic und pillow nur für die Schleifen). Gerechnet wurde auf einem Laptop, mit 4 Teilen parallel.

**Aufbau.** Die Notebooks erwarten ihre Dateien unter festen Namen, deshalb ist der Arbeitsordner so abgebildet, wie er war. In Code und Protokollen heißt der zweite Datensatz intern `bruecke`.

```
FlowSolver/
├── FlowSolver1.ipynb                        Hauptdatensatz laden, 196 Teile prüfen, Messfunktion
├── Flowsolver_Keim.ipynb                    Aufteilung 100 / 93, der Keim
├── FlowSolver_Schleife_Audit-Nachtrag_kurz.ipynb   halbautomatische Schleife, Runden 1 bis 9, Audit-Nachtrag
├── FlowSolver_Autoresearch_Nachtrag.ipynb   automatische Schleife (Runde 10), Nachträge
├── zelle_uebersicht.py                      zweiter Datensatz: Übersicht
├── zelle_bruecke30.py                       zweiter Datensatz: 30 Teile laden und rechnen
├── vergleich.py                             Messfunktion
├── aufteilung.csv, pruefung_196.csv, plan_v5.json, formelsammlung.md
├── solver_runde1.py … solver_runde9.py      Löser je Runde, mit 5.1 und 6.1
├── autoresearch_runde10/
│   ├── solver_start.py, basis.csv           Ausgangspunkt (Runde 9)
│   ├── iter_01/ … iter_04/                  Iterationen der Schleife
│   ├── iter_05/                             letzter Aufruf (gezielter Auftrag an 00010432)
│   ├── solver_bestes.py                     eingefrorener Löser (Prüfsumme d0ea2b1c…)
│   ├── test_100_runde10.csv                 Ergebnisse auf den 100 Entwicklungsteilen vom 1. Dezember
│   └── nachpruefung/                        laeufe.jsonl, nachpruefung.csv, test_laeufe.jsonl
├── test_93_runde10/test_93_runde10.csv      Testergebnisse vom 1. Dezember
├── bruecke_v5/bruecke_v5.csv                dasselbe für den zweiten Datensatz
├── auswertung/anteil_anspritznah.csv        Kennwert aus „Einzelne Ausreißer“
└── bilder/
```

Jeder Iterationsordner enthält die Antwort des Modells (`antwort.md`), seine Überlegungen (`denken.txt`), die Werkzeugaufrufe (`werkzeuge.json`), die Änderung am Code (`aenderung.diff`), den gemessenen Löser (`solver_gemessen.py`) und die Messung (`messung.csv`).

**Schritte.**

1. **Hauptdatensatz laden.** Die erste Zelle von `FlowSolver1.ipynb` lädt `data.zip` (2 GB) von Zenodo nach `spritzguss_daten`. `pruefung_196.csv` und `aufteilung.csv` liegen schon bei.
2. **Zweiter Datensatz laden.** `zelle_uebersicht.py` liest nur das Inhaltsverzeichnis und die Protokolle des großen Archivs (32,8 GB) und schreibt `uebersicht_v5.csv`. `zelle_bruecke30.py` übernimmt die Reihenfolge aus `plan_v5.json` und lädt nur die 30 Teile nach `spritzguss_daten_neu`. Danach werden die 30 Teile einmal mit dem eingefrorenen Löser gerechnet, im Ablauf vom 1. Dezember.
3. **Test im gesicherten Ablauf.** Im Notebook `FlowSolver_Autoresearch_Nachtrag.ipynb`, Abschnitt 9, die zweite Codezelle in einem frischen Kernel ausführen. Sie rechnet den eingefrorenen Löser auf allen 223 Teilen, misst jedes Teil gegen Moldflow und schreibt die Ergebnisse nach `autoresearch_runde10/nachpruefung/test_laeufe.jsonl`. Die Datei enthält für jedes Teil eine Zeile mit dessen Kennzahlen. Daraus sind die Zahlen in [Ergebnis auf einen Blick](#ergebnis-auf-einen-blick) und [Ergebnisse im Detail](#ergebnisse-im-detail) berechnet, ebenso die Abweichungen in [Einzelne Ausreißer](#einzelne-ausreißer). Zusätzlich vergleicht die Zelle jedes Ergebnis mit dem Lauf vom 1. Dezember: die Kennzahlen immer, die Füllzeit je Knoten nur, wenn die Füllzeiten von damals vorliegen. Diese liegen wegen ihrer Größe nicht im Repository. Der Lauf dauert rund 4,5 Stunden.
4. **Nachprüfung der Schleife.** Im selben Abschnitt die erste Codezelle, ebenfalls in einem frischen Kernel. Sie rechnet die sechs Stände der automatischen Schleife (Runde 9, Iterationen 1 bis 4, letzter Aufruf) auf den 13 Teilen neu.
5. **Prüfung der Runden 1 bis 9.** Die beiden Zellen des Audit-Nachtrags am Ende von `FlowSolver_Schleife_Audit-Nachtrag_kurz.ipynb`.

Die Zellen oberhalb der Nachträge sind die Schleifen selbst. Sie rufen die API auf und sind zum Nachlesen gedacht, nicht zum erneuten Ausführen.

## Daten, Lizenz, Dank

**Daten.** Die Referenzdaten stammen aus zwei öffentlichen Datensätzen von Julian Greif und Nils Meyer (Universität Augsburg). Beide stehen unter der Lizenz CC BY 4.0:

- Greif, J., Meyer, N. (2025): *Injection Molding Simulations with Artificially Enhanced Warpage* (Version 1). Zenodo. https://doi.org/10.5281/zenodo.17831586
- Meyer, N., Greif, J. (2026): *Injection Molding Simulations* (Version 5). Zenodo. https://doi.org/10.5281/zenodo.18598121

Die Geometrien in beiden Datensätzen stammen aus dem ABC-Datensatz (Koch et al., 2019: *ABC: A Big CAD Model Dataset For Geometric Deep Learning*, CVPR); das Urheberrecht an den CAD-Modellen liegt bei ihren Erstellern. Simuliert wurde mit Autodesk Moldflow 2023.

Die Datensätze selbst liegen nicht in diesem Repository, sie werden von Zenodo geladen (siehe [Reproduzieren](#reproduzieren)). Die Ergebnistabellen und Bilder hier sind aus diesen Daten abgeleitet: Sie zeigen Geometrien und Füllzeiten aus den Datensätzen, ergänzt um die Ergebnisse des Lösers.

**Lizenz.** Der Code dieses Projekts steht unter der MIT-Lizenz, siehe [`LICENSE`](LICENSE). Für die Referenzdaten gelten die oben genannten Lizenzen der Datensätze.

**Dank.** Ich danke Julian Greif und Nils Meyer dafür, dass sie ihre Simulationsdaten frei zugänglich gemacht haben. Ohne diese Daten wäre das Projekt nicht möglich gewesen.
