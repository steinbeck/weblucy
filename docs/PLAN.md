# WebLucy 2: LUCY im Browser — Plan

Stand 2026-12-17. Ziel: WebLucy wird eine vollständige, verbesserte Neuimplementierung von LUCY
(Steinbeck, Dissertation Bonn 1995; Angew. Chem. 1996, 35, 1984) für die Vorlesung MC 3.1.a
Chemieinformatik. Eingabe im LSD-Format statt des alten LUCY-Formats.

## Quellen

| Quelle | Ort | Wofür |
|---|---|---|
| Dissertation (Neusatz) | `~/Dropbox/develop/chris-thesis/neusatz/kapitel/LUCFUNC.tex`, `MOLFUNC.tex` | Oberfläche, Arbeitsablauf, Algorithmus |
| Reifste C-Fassung von MOL | `~/Dropbox/Backup/Backup Bonn 1995/PROGRAM/MOL/COLCTEST/MOL.C` (2. 11. 1995) | `analyse_coloc()`, `make_bond()`, `test_global()`, Hetero-Optionen, Ringgröße |
| Ältere Fassungen | `Lucy_Mol_Code*/mol.c` (Revision 15. 2. 1995, ohne HMBC-Deutung), `LUCY-VM/LUCY/LUCY_DLL/LUCY.C` (DLL der VB-Oberfläche) | Vergleich |
| Testdaten 1995 | `COLCTEST/*.LUC`, `*LUCY.REP`, `*.OUT` | Rückvergleich (Pinen: 7 vervollständigte Matrizen, 2 Treffer) |
| Vorlesung | `Neugestaltung 2026/folien/07-…`, `08-…`, `09-…`, `T8-RECHERCHE.md` | Begriffe, Beispiele, didaktische Anforderungen |
| LSD | `~/Dropbox/develop/LSD-3.4.10/MANUAL_ENG.html`, Binärdatei `~/opt/ailsa-bin/lsd` | Format, Referenzlösungen |

## Was LUCY tut (Kern, nach MOL.C 1995)

1. **Vorbesetzung.** Bindungen aus HH-COSY (³J_HH ⇒ C–C gebunden) und vom Nutzer gesetzte Bindungen
   kommen fest in die Bindungsmatrix.
2. **HMBC-Deutung (`analyse_coloc`).** Jedes HMBC-Kreuzsignal „C_a ↔ H an C_b“ wird nacheinander als
   ²J (Bindung a–b) oder ³J (a–X–b für jedes andere Atom X) gedeutet. Eine Deutung, nach der ein Atom zu
   viele Bindungen hätte, wird gestrichen; sonst geht es rekursiv zum nächsten Signal (Entscheidungsbaum).
3. **Vervollständigung (`make_bond`).** Am Blatt füllt eine Tiefensuche die freien Zellen der unteren
   Dreiecksmatrix spaltenweise. Am Ende jeder Spalte muss das Atom genau satt sein (`atom_status_ok`),
   sonst wird der Zweig abgeschnitten.
4. **Endabnahme (`test_global`).** Valenzen, alle HMBC-Signale ≤ 2 Bindungen, Zusammenhang, Duplikate
   (Morgan-Zahlen), keine Hetero-Hetero-Bindungen (Option), Mindestringgröße (Option).
5. **Mehrfachbindungen.** MOL setzt nur Einfachbindungen; sp²-Atome bekommen eine um eins verringerte
   Bindigkeit (σ-Gerüst). Die Doppelbindungen ergeben sich danach aus der Paarung der sp²-Atome.

## Gefundene Fehler im alten Code (belegt durch Testläufe)

- **MOL.C 1995, `find_next_coloc_signal()`:** Liegt ein HMBC-Signal zwischen den beiden
  höchstnummerierten C-Atomen (Zelle `ElementCount(0)`, `ElementCount(0)−1`), springt die Suche über das
  Ende der Matrix hinaus und liest fremden Speicher (AddressSanitizer: heap-buffer-overflow).
- **MOL.C 1995 und alle älteren Fassungen, Duplikaterkennung:** Die Morgan-Zahlen werden ohne Element
  und ohne H-Zahl gebildet; im σ-Gerüst sind sie reine Graphinvarianten. Zwei verschiedene Verbindungen
  mit gleichem Gerüst gelten als Duplikat. Beispiel C₄H₁₀O mit fester H-Verteilung: Diethylether und
  Methylpropylether haben dasselbe Gerüst, MOL meldet 1 Treffer statt 2.
- Kleineres: falsche Einrückung in `print_matrix()` (Bericht listet auch Nicht-Bindungen), `argc<1`
  statt `argc<2`, Operator-Vorrang in Zeile 812, feste Puffer (50 bzw. 120 gespeicherte Treffer).
- **WebLucy (alt):** zwei Schweratome werden im Schrittmodus nie fertig; der Strukturzähler zählt
  dieselbe Struktur mehrfach; die stille Erzeugung ordnet H-Zahlen über Elementgrenzen hinweg und
  verliert so Strukturen (tert-Butanol bei C₄H₁₀O, Harnstoff, Kohlensäure; `OC2H6` ergibt nichts).
  Folge für Folie 18 in Termin 7: Die Angabe „18 Strukturen, davon 7 verschieden“ stimmt nicht,
  es waren 6 verschiedene.

## Architektur

Statische Seite ohne Build-Schritt (GitHub Pages), Kern in reinem JavaScript, in Node testbar.

- `js/lucy-core.js` — LSD-Parser, Problemaufbau, LUCY-Generator (HMBC-Deutungsbaum, Vervollständigung,
  Endabnahme, Verteilung der Mehrfachbindungen), SMILES-Schreiber. Als Generator-Funktion geschrieben:
  Die Oberfläche kann Schritt für Schritt laufen, der Web Worker rechnet dieselbe Logik am Stück.
- `js/explorer.js` — der bisherige Bindungsmatrix-Explorer (Termin 7), Fehler behoben.
- `js/lucy-ui.js`, `js/worker.js`, `js/depict.js` (RDKit.js, lokal unter `vendor/rdkit`), `js/i18n.js`.
- `examples/*.lsd` — Lehrbeispiele mit erwarteten Lösungszahlen (aus LSD gerechnet).
- `tests/*.test.js` — `node --test`, u. a. Abgleich mit LSD und Regressionen für die alten Fehler.

RDKit.js ersetzt Kekule.js und den Zeichendienst des Cheminformatics Microservice: Zeichnung,
kanonische SMILES und Duplikaterkennung laufen lokal im Browser, ohne fremde Schnittstelle.

## Oberfläche (Elemente der alten LUCY-Oberfläche → WebLucy)

| LUCY 1995 | WebLucy |
|---|---|
| Summenformel-Eingabe | Summenformel → Atomtabelle anlegen; oder LSD-Datei laden |
| Atomcharakteristika (H-Zahl, Bindigkeit) | Atomtabelle: Element, Hybridisierung, H-Zahl, δC, δH |
| CH-COSY-Tabelle | HSQC-Tabelle |
| CH-COLOC-Diagramm (Klickmatrix) | HMBC-Klickmatrix (Zeilen H, Spalten C) |
| HH-COSY-Matrix | COSY-Klickmatrix |
| Molmatrix, Bindungen setzen | Bindungsmatrix, `BOND` per Klick |
| Optionen: Mindestringgröße, keine Hetero-Hetero-Bindungen | dieselben Optionen; dazu ⁴J zulassen (`ELIM`) |
| Hetero-Attachment ja/nein/unbekannt | Tabelle, übersetzt in `PROP`-Bedingungen |
| Lauf mit Zählern in der Statusleiste | Lauf mit Zählern; Schrittmodus mit Deutungsbaum |
| Strukturanzeige (MDRAW, nummeriert) | Strukturgalerie mit LSD-Nummern, kanonische SMILES |
| Laden/Speichern, „Save Summary“ | LSD laden/speichern, SMILES-Liste auf Knopfdruck |

Neu gegenüber 1995: Schrittmodus mit sichtbarem Deutungsbaum (Folie 5 aus Termin 9), farbige
Bindungsmatrix (HMBC rot, COSY blau, BOND ocker wie auf den Folien), Zähler „probiert, gestrichen,
vervollständigt, Lösungen, verschieden“, Randbedingungen einzeln an- und abschaltbar, ⁴J-Falle.

## Phasen

1. **Kern und Tests.** Parser, Generator, Mehrfachbindungen, SMILES; Tests gegen LSD (Pinen 2 bzw. 20
   Lösungen, Butan-2-ol, Essigester mit ⁴J-Falle) und gegen die alten Fehler.
2. **Explorer reparieren.** Zwei-Atom-Fall, Zähler, H-Verteilung; Zeichnung lokal; stille Erzeugung
   ohne ungefragten Download, mit „erzeugt / verschieden“.
3. **LUCY-Oberfläche.** Datensatz, Tabellen, Klickmatrizen, Optionen, Lauf im Worker, Ergebnisgalerie.
4. **Schrittmodus.** Deutungsbaum, farbige Matrix, Gründe für gestrichene Zweige.
5. **Feinschliff.** Deutsch/Englisch, Gestaltung nach den Folien, README und Hilfe.

Push und damit Veröffentlichung nur nach Rückfrage.
