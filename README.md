# PC-377 · Wann ein außergewöhnlicher Punkt die Messpräzision verbessert

**Ein außergewöhnlicher Punkt kann bei gleichem Lichtbudget präziser sein als jede zulässige gewöhnliche Einstellung.** Ob er das ist, lässt sich an der Änderung des tatsächlich gemessenen Ausgangszustands berechnen. Dafür müssen die physikalische Stärke des gesuchten Signals, die optischen Eingänge, die Auslese, die Messdauer und die erlaubten Vergleichsgeräte feststehen. Eine Aufspaltung von Resonanzfrequenzen allein reicht für diesen Schluss nicht.

Die Quanten-Fisher-Information (QFI) gibt hier an, wie viel Information eine optimale Messung über eine kleine Änderung des Signals liefert. Bei gleichen übrigen Bedingungen bedeutet ein höherer Wert eine kleinere erreichbare lokale statistische Unsicherheit.

| Experiment | Belegtes Ergebnis |
|---|---|
| Zwei gekoppelte Resonatoren starten leer. Ein kohärenter Lichtpuls beleuchtet den ersten, der zweite liefert den einzigen beobachteten Ausgang. | Bei jeder positiven Messdauer und mittleren Photonenzahl liefert der außergewöhnliche Punkt mehr QFI als jede zulässige Verstimmung. Jedes Vergleichsgerät darf seinen kohärenten Lichtpuls und die Messung selbst optimieren. Im Zahlenbeispiel beträgt die QFI pro Photon ungefähr 1,15328 am außergewöhnlichen Punkt und 0,79106 bei einer der untersuchten Verstimmungen. [Beweis und Pulsrechnung](pulse.md) |
| Zwei passive Moden, eine davon wird anfangs geladen und am Ende ausgelesen. Alle Quantensonden mit gleichem mittlerem Photonenbudget und zugänglicher Referenz sind erlaubt. | Bei zwei eingesetzten Photonen erreicht einfaches Photonenzählen am außergewöhnlichen Punkt die exakt optimale QFI 2,08770. Für jede diagonalisierbare Einstellung liegt selbst die beste mögliche Quantenmessung darunter. [Beweis für beliebige Eingaben](gaussian.md) |
| Passiver Sensor mit vorgeschriebenem Mindestabklingen aller Resonanzen und stationärer kohärenter Beleuchtung. | Für zwei oder mehr Moden ist die größte mögliche QFI pro einfallendem Photon samt allen Gleichheitsbedingungen bestimmt. Ein kalibrierter Zweimodensensor erreicht bei normierter Signalstärke und Abklingrate den Wert 64. Jede diagonalisierbare Vergleichsschaltung derselben Klasse bleibt darunter. Für beliebige Quantenzustände genügt hier eine Begrenzung der mittleren Photonenzahl allein nicht. Ein bereits eingeschwungener Sensor und ein leer gestarteter Pulsversuch haben verschiedene Vorbereitungen. [Scharfe Streuschranke und Mehrphotonenfall](passive.md) |
| Zwei Moden messen eine Kraft über ein gemeinsames Reservoir. | Ein diagonalisierbarer Sensor erzeugt bei derselben Kopplungsstärke exakt denselben zeitlichen Homodyn-Messverlauf. Mit optimierter Auslese steigt seine QFI im konkreten Beispiel von 21,68 auf 37,71 gegenüber dem außergewöhnlichen Punkt. Beide Geräte senden ohne Kraftsignal im Messzeitraum durchschnittlich 3,36 Photonen in die beobachtete Leitung. [Rausch- und Energiebilanz](reservoirs.md) |

**Strikt besser kann beliebig knapp besser heißen.** In den positiven Beispielen nähern sich gewöhnliche Einstellungen dem außergewöhnlichen Punkt beliebig weit an. Ein garantierter Mindestabstand in der Leistung erfordert eine zusätzliche Grenze, etwa einen minimalen Resonanzabstand. Der allgemeine Beweis berücksichtigt auch reine Ausgangszustände, bei denen ein stetiges Verhalten der QFI nicht ohne Weiteres vorausgesetzt werden kann. [Allgemeines Vergleichskriterium](comparison.md) · [Berechnung aus dem Hamiltonoperator und den Rauschkanälen](gaussian.md)

Die Ergebnisse umfassen einen allgemeinen Vergleichstest und exakt gelöste Sensorfamilien. Für eine neu vorgegebene Hardwareklasse sind deren tatsächliche Beschränkungen in den Test einzusetzen. Die Beispiele übernehmen die publizierten optischen Plattformen mit Quellenangabe. Ein Experiment im Labor gehört nicht zu diesem Beitrag. [Offizielle Aufgabe](https://openrsi.foundation/openrsi-physics/#commons/p/PC-377) · [Lau und Clerk](https://doi.org/10.1038/s41467-018-06477-7) · [Loughlin und Sudhir](https://arxiv.org/abs/2401.04825) · [Wiersig und Rotter](https://arxiv.org/abs/2603.10614) · [Wang et al.](https://arxiv.org/abs/2611.22125)

## Reproduktion

Vom Projektordner aus lassen sich alle fünf Programme mit der Python-Standardbibliothek ausführen. Die gespeicherten Ausgaben enthalten die Parameter und Vergleichswerte.

~~~sh
python3 -I verify_comparison.py
python3 -I verify_gaussian.py
python3 -I verify_pulse.py
python3 -I verify_passive.py
python3 -I verify_reservoirs.py
~~~

[Allgemeiner Vergleich](comparison_output.txt) · [Gaußsche Zustände](gaussian_output.txt) · [Lichtpulse](pulse_output.txt) · [Stationäre Streuung](passive_output.txt) · [Gemeinsames Reservoir](reservoirs_output.txt) · [Arbeitsprotokoll](log.md)

Physics Commons führt [Beitrag #110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110) am 23. Dezember 2026 mit dem Status **Audited**. Für einen abgegrenzten Teil der Aufgabe gibt es inzwischen ein Prüfprogramm. Der Status bezieht sich auf die eingereichte Fassung.
