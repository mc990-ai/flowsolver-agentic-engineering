# Formelsammlung für den Füllrechner

Die Zahlen stehen mit Dezimalpunkt, damit sie sich direkt in Code übernehmen lassen. Alle Kennwerte stammen aus dem Materialblatt. Die Herleitung von Formel 2 steht im Lerndokument im Abschnitt „Physik: Strömung im Spalt".

## Zeichen und Einheiten

- Q: Volumenstrom in m³/s
- V: Volumen des Teils in m³
- t_vorgabe: vorgegebene Füllzeit in s
- v: mittlere Geschwindigkeit der Schmelze in m/s
- h: Wanddicke in m
- L: Länge eines Wegstücks in m
- dp: Druckabfall in Pa (100 000 Pa = 1 bar)
- eta: Zähigkeit in Pa·s
- gamma: Scherrate in 1/s
- T: Temperatur in Kelvin
- delta: Dicke der erstarrten Randschicht in m
- alpha: Temperaturleitfähigkeit in m²/s
- t: Zeit in s
- k: Wärmeleitfähigkeit der Schmelze in W/(m·K)
- rho: Dichte in kg/m³
- c: spezifische Wärme in J/(kg·K)
- HTC: Wärmeübergang Schmelze zu Werkzeug in W/(m²·K)
- T_wand: Werkzeugtemperatur in K

## 1. Volumenstrom

Q = V / t_vorgabe

Der Volumenstrom ist während der ganzen Füllung gleich. Das benutzt der Keim schon.

Beispiel Teil 00010765: Q = 0.000076227 m³ / 0.30 s = 0.000254 m³/s, das sind 254 cm³ pro Sekunde.

## 2. Strömung im Spalt

Mittlere Geschwindigkeit:

v = h² / (12 * eta) * dp / L

Nach dem Druckabfall umgestellt:

dp = 12 * eta * L * v / h²

Was die Formel sagt: Der Druckabfall wächst mit der Zähigkeit, mit der Länge und mit der Geschwindigkeit. Er sinkt mit dem Quadrat der Wanddicke. Halbe Wanddicke bedeutet vierfachen Druckabfall.

Beispiel: eta = 100 Pa·s, L = 0.1 m, v = 0.1 m/s.

- h = 0.002 m: dp = 12 * 100 * 0.1 * 0.1 / (0.002 * 0.002) = 12 / 0.000004 = 3 000 000 Pa = 30 bar
- h = 0.001 m: dp = 12 * 100 * 0.1 * 0.1 / (0.001 * 0.001) = 12 / 0.000001 = 12 000 000 Pa = 120 bar

## 3. Druckabfall entlang eines Weges

dp_Weg = Summe über alle Wegstücke von 12 * eta * L * v / h²

Die Schmelze kommt dort zuerst an, wo diese Summe am kleinsten ist. Das ist der Weg des kleinsten Widerstands und nicht unbedingt der kürzeste Weg.

Der Keim rechnet nur mit der Summe der Längen L. Er behandelt also Zähigkeit, Geschwindigkeit und Wanddicke so, als wären sie überall gleich.

## 4. Scherrate im Spalt

gamma = 6 * v / h

Die Scherrate wird für die Zähigkeit in Formel 5 gebraucht.

Beispiel Bogen von Teil 00010765: Querschnitt 0.048 m breit und 0.011 m dick.

- v = Q / Querschnitt = 0.000254 / (0.048 * 0.011) = 0.481 m/s
- gamma = 6 * 0.481 / 0.011 = 262 1/s

## 5. Zähigkeit nach Cross-WLF

eta = eta0 / (1 + (eta0 * gamma / TAUS)^(1 - n))

eta0 = D1 * exp(-A1 * (T - D2) / (A2 + T - D2))

Kennwerte:

- n = 0.3251
- TAUS = 20200 Pa
- D1 = 5.82E+11 Pa·s
- D2 = 263.15 K
- A1 = 26.137
- A2 = 51.6 K
- Massetemperatur T = 543.15 K (270 °C)

Zur Kontrolle: bei 270 °C in Ruhe 151.4 Pa·s, bei gamma = 1000 1/s 30.9 Pa·s.

Beispiel Bogen von Teil 00010765, weitergerechnet:

- eta bei 270 °C und gamma = 262 1/s: 58.7 Pa·s
- Druckabfall über 0.15 m Bogen nach Formel 2: dp = 12 * 58.7 * 0.15 * 0.481 / (0.011 * 0.011) = 420 000 Pa = 4.2 bar

## 6. Erstarrte Randschicht

delta = 0.73 * Wurzel(alpha * t)

h_frei = h - 2 * delta

- alpha = 7.7E-08 m²/s
- t ist die Zeit, seit die Schmelze an dieser Stelle die Wand berührt.
- h_frei ist die Wanddicke, die für die Strömung übrig bleibt. Die Randschicht wächst von beiden Wänden, deshalb zweimal delta.

Wann die Formel gilt: Sie beschreibt Schmelze, die steht. Wo Schmelze durchfließt, bleibt die Randschicht ungefähr gleich dick, weil heiße Schmelze von stromaufwärts den Wärmeverlust ausgleicht. Nahe am Anspritzpunkt bleibt sie bis zum Ende der Füllung dünn. Schnell wächst sie nur dort, wo die Strömung stoppt oder sehr langsam wird.

Beispiel Wand 1.9 mm, 0.6 s: delta = 0.157 mm pro Seite, h_frei = 1.59 mm, Widerstand (1.9 / 1.59)³ = 1.72-fach. Wer die Formel auch in Bereichen mit Durchfluss anwendet, rechnet dort bis zu 72 % zu viel Widerstand.

Woher die 0.73 kommt: Sie folgt aus den drei Temperaturen Schmelze 270 °C, Wand 45 °C und Erstarren unter 134 °C. Gerechnet ist mit einer Wand, die sofort 45 °C hat. Das ist eine Näherung, die die Schicht eher zu dick schätzt.

Beispiele:

- nach 0.05 s: delta = 0.05 mm
- nach 0.3 s: delta = 0.11 mm
- nach 1 s: delta = 0.20 mm
- nach 5 s: delta = 0.46 mm

Was man daran sieht: Bei dicken Wänden und kurzen Füllzeiten spielt die Randschicht kaum eine Rolle. Bei einer Wand von 1 mm und 5 s Füllzeit nimmt sie fast die ganze Dicke weg.

## 7. Temperatur der Schmelze entlang des Fließwegs

Die Schmelze kommt mit 270 °C an und kühlt unterwegs an der Wand ab. Durch Scherung wird sie etwas erwärmt. Ihre Temperatur geht in eta0 aus Formel 5 ein.

Wie stark: eta0 bei 270 °C = 151.4 Pa·s, bei 260 °C = 171.8 Pa·s, bei 250 °C = 196.6 Pa·s. 20 K kälter heißt also rund 30 % zäher.

Kennwerte aus dem Materialblatt:

- k = 0.244 W/(m·K)
- rho = 940.5 kg/m³
- c = 3350 J/(kg·K), also rho * c = 3 150 675 J/(m³·K)
- alpha = 7.7E-08 m²/s
- HTC = 5000 W/(m²·K)
- T_wand = 318.15 K (45 °C)

### 7a. Wärme aus der Scherung, pro Volumen

q_scher = eta * gamma²   (in W/m³)

Beispiel Bogen von Teil 00010765: eta = 58.7 Pa·s, gamma = 262 1/s.

- q_scher = 58.7 * 262 * 262 = 4 029 000 W/m³
- Erwärmung: 4 029 000 / 3 150 675 = 1.3 K pro Sekunde

### 7b. Wärmeverlust an die Wand

Wärmestrom pro Fläche:

q_wand = (T - T_wand) / (1 / HTC + s / k)

s = Wurzel(pi * alpha * t_k)

- t_k ist die Zeit, seit die Schmelze an dieser Stelle die Wand berührt.
- s ist die Tiefe, bis zu der die Abkühlung von der Wand aus in die Schmelze reicht.
- 1 / HTC ist der Widerstand an der Grenze zum Werkzeug, s / k der Widerstand der abgekühlten Schicht.

Pro Volumen, mit zwei Wänden im Abstand h:

q_verlust = 2 * q_wand / h

Das ist eine Näherung: Sie behandelt die Schmelze so, als wäre sie dicker als die abgekühlte Schicht, und die Wand so, als hätte sie überall 45 °C.

Beispiel T = 543.15 K (270 °C), t_k = 0.1 s:

- s = Wurzel(3.1416 * 7.7E-08 * 0.1) = 0.000156 m = 0.16 mm
- Widerstand = 1 / 5000 + 0.000156 / 0.244 = 0.000200 + 0.000637 = 0.000837 m²·K/W
- q_wand = (543.15 - 318.15) / 0.000837 = 268 700 W/m²
- h = 0.011 m (Bogen): q_verlust = 2 * 268 700 / 0.011 = 48 850 000 W/m³, Abkühlung 48 850 000 / 3 150 675 = 15.5 K pro Sekunde
- h = 0.002 m: q_verlust = 2 * 268 700 / 0.002 = 268 700 000 W/m³, Abkühlung 85.3 K pro Sekunde

Zum Vergleich bei t_k = 0.01 s: s = 0.05 mm, q_wand = 560 300 W/m², bei h = 0.011 m Abkühlung 32.3 K pro Sekunde. Am Anfang kühlt es also am stärksten.

### 7c. Temperaturbilanz

dT / dt = (q_scher - q_verlust) / (rho * c)

Die Temperatur wandert mit der Schmelze: Ein Element, das neu gefüllt wird, bekommt die Temperatur der Schmelze, die zu ihm fließt. Danach ändert sie sich nach dieser Bilanz. Mit der neuen Temperatur wird eta0 nach Formel 5 neu berechnet.

Was man an den Zahlen sieht: Bei dicken Wänden wie dem Bogen ist die Abkühlung gering, die Scherwärme noch geringer. Bei dünnen Wänden kühlt die Schmelze schnell ab und wird merklich zäher.

## Vier Tatsachen ohne Formel

1. Die echte Füllzeit liegt 0.75 % bis 4.25 % über der vorgegebenen, im Durchschnitt 2.24 %. Grund: Das Material wird im Teil dichter, vor allem durch Abkühlung, und es muss mehr hinein. Die Einlassdichte ist 0.9405 g/cm³.
2. Moldflow hat ohne Trägheit und ohne Schwerkraft gerechnet. Beides muss nicht nachgebaut werden.
3. Die Wanddicke h ist kein Input. Der Solver muss sie aus dem Netz selbst bestimmen.
4. Moldflow füllt bis kurz vor voll mit festem Volumenstrom und schaltet dann auf Druckregelung um. Der Umschaltpunkt wird von Moldflow automatisch gewählt und ist kein Input: bei den Entwicklungsteilen zwischen 98.88 % und 99.94 % des Volumens, im Durchschnitt 99.77 %. Den Rest füllt Moldflow mit dem Druck, der beim Umschalten anlag. Der Volumenstrom sinkt dabei, und das Teil ist nach weiteren 0 % bis 1.2 % der vorgegebenen Füllzeit voll, im Durchschnitt nach 0.27 %. Wer den Vorgang so nachbilden will: mit festem Volumenstrom bis zu einem Umschaltpunkt im Bereich 98.88 % bis 99.94 % füllen, im Durchschnitt 99.77 %, danach mit festem Druck.
