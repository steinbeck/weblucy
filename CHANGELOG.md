# WebLucy – Änderungen

Die Versionsnummer steht oben links neben „WebLucy“. Neue Version setzen: `tools/bump-version.sh X.Y.Z`.

## 2.3.0 (2026-12-17)

- Alle Listenbefehle von LSD (`GREQ`, `LEEQ`, `GRTH`, `LETH`, `UNIO`, `INTE`, `DIFF`, `CHAR`, `CPOS`, `CNEG`),
  damit auch AILSA-Dateien gelesen werden.
- Hinweis beim Einlesen, wo LSD anders rechnen würde: HMBC über drei Bindungen ohne `ELIM`, COSY über vier
  Bindungen. WebLucy nimmt Pfadlängen wörtlich; die Über-Seite nennt die Abweichungen und erklärt `ELIM` genauer.
- Meldungen des Rechenkerns haben Kennungen und erscheinen in der deutschen Ansicht auf Deutsch.

## 2.2.0 (2026-12-17)

- Polycarpol (C₃₀H₄₈O₂, 42 HMBC, der größte Fall der Doktorarbeit) im Beispielmenü. 1995 brauchte LUCY
  65 Minuten, WebLucy rechnet alle Lösungen in einem Bruchteil einer Sekunde.
- Schrittmodus wahlweise „engstes Signal zuerst“ (Optionen): Es wird immer das Signal mit den wenigsten
  noch möglichen Deutungen gedeutet; hat ein offenes Signal keine mehr, endet der Zweig sofort. Der
  Deutungsbaum folgt dann dem Weg der Suche. Für Polycarpol voreingestellt, sonst LUCYs Reihenfolge.

## 2.1.0 (2026-12-17)

- Versionsnummer in der Kopfzeile; die Dateien tragen sie als `?v=`, damit der Browser nach einem
  Update die neuen lädt.
- Generator: Deutungen, die an einem schon gesättigten Atom eine neue Bindung bräuchten, werden vorab
  gestrichen; sind beide Atome eines Signals gesättigt und zu weit auseinander, endet der Zweig sofort
  (abschaltbar, um das Verhalten von 1995 zu zeigen). Gleiche Lösungen, etwa ein Viertel der Deutungen.
- Bindungsmatrix: Spalte mit den H-Zahlen; Heteroatome lesbar („O5“ statt „05“).
- Bindungsmatrix zeigt bei einer gefundenen Lösung deren Doppel- und Dreifachbindungen.
- Daten und Lauf auf getrennten Reitern; Deutungsbaum und Matrix nebeneinander, nichts springt mehr,
  das Tempo lässt sich während des Laufs ändern; Pfeil rechts / Bild ab macht einen Schritt.
- RDKit lädt im Browser (Strukturbilder und Duplikaterkennung fehlten in 2.0.0).

## 2.0.0 (2026-12-17)

- Neufassung als LUCY im Browser: LSD-Eingabe, HMBC-Deutungsbaum (²J/³J), Vervollständigung per
  Tiefensuche, Verteilung der Mehrfachbindungen, Bredt-Regel, `ELIM`; Schrittmodus mit Begründungen;
  Lösungsgalerie mit kanonischen SMILES (RDKit.js, lokal).
- Datenmasken wie in LUCY 1995: Atomtabelle, HSQC, HMBC- und COSY-Klickfelder, Bindungen, Optionen,
  LUCYs Vorverarbeitung aus den Verschiebungen.
- Beispiele aus der Vorlesung und neun Datensätze der Doktorarbeit; Lösungszahlen wie LSD.
- Alter Explorer als Ansicht „Bindungsmatrix“, mit behobenen Fehlern (zwei Schweratome, doppelt
  gezählte Strukturen, verlorene H-Verteilungen, ungefragter Download).
- Deutsch und Englisch.

## 1.0 (2026-01-05)

- Ursprüngliches WebLucy: Bindungsmatrix aus der Summenformel, Bindungseinfügung per Tiefensuche,
  stille Erzeugung.
