# WebLucy – changes

The version number is shown at the top left next to “WebLucy”. Set a new version with
`tools/bump-version.sh X.Y.Z`.

## 2.5.0 (2026-12-17)

- 138 real datasets from the Ailsa benchmark (nmrXiv data, LSD input by the Ailsa agents, CC BY 4.0) in a
  separate menu. WebLucy solves each within ten seconds (median 0.1 s); the published structure is among the
  solutions and is shown and marked in the gallery only on request.
- LSD execution commands `MAXT`, `CCLA`, `COUF`, `STOF` are accepted silently.

## 2.4.1 (2026-12-17)

- A click on the logo “WebLucy” at the top left leads to the front page (a `?lang=` in the link is kept).

## 2.4.0 (2026-12-17)

- English is now the main language. German is used for browsers set to German, via the toggle in the top bar,
  or with `?lang=de` in the link.
- Comments in the example files, the changelog and the page shell are in English; a few English interface
  texts were polished.

## 2.3.0 (2026-12-17)

- All list commands of LSD (`GREQ`, `LEEQ`, `GRTH`, `LETH`, `UNIO`, `INTE`, `DIFF`, `CHAR`, `CPOS`, `CNEG`),
  so that AILSA files can be read as well.
- Notes when reading a file where LSD would compute differently: HMBC beyond three bonds without `ELIM`,
  COSY beyond four bonds. WebLucy takes path lengths as written; the About page lists the deviations and
  explains `ELIM` more precisely.
- Messages of the core carry codes and are shown in German in the German interface.

## 2.2.0 (2026-12-17)

- Polycarpol (C₃₀H₄₈O₂, 42 HMBC, the largest case of the PhD thesis) in the example menu. In 1995 LUCY
  needed 65 minutes; WebLucy computes all solutions in a fraction of a second.
- Step mode optionally “most constrained signal first” (Options): the signal with the fewest remaining
  interpretations is always interpreted next; if an open signal has none left, the branch ends at once.
  The interpretation tree then follows the path of the search. Preset for polycarpol, LUCY’s order otherwise.

## 2.1.0 (2026-12-17)

- Version number in the top bar; the files carry it as `?v=`, so that browsers load the new ones after an
  update.
- Generator: interpretations that would need a new bond at an already saturated atom are dropped beforehand;
  if both atoms of a signal are saturated and too far apart, the branch ends at once (can be switched off to
  show the behaviour of 1995). Same solutions, about a quarter of the interpretations.
- Bond matrix: column with the H counts; readable heteroatom labels (“O5” instead of “05”).
- The bond matrix shows the double and triple bonds of a found solution.
- Data and run on separate tabs; interpretation tree and matrix side by side, nothing jumps any more, the
  speed can be changed during a run; arrow right / page down performs one step.
- RDKit loads in the browser (structure drawings and duplicate detection were missing in 2.0.0).

## 2.0.0 (2026-12-17)

- New version as LUCY in the browser: LSD input, HMBC interpretation tree (²J/³J), completion by depth-first
  search, distribution of multiple bonds, Bredt’s rule, `ELIM`; step mode with explanations; solution
  gallery with canonical SMILES (RDKit.js, local).
- Data forms as in LUCY 1995: atom table, HSQC, clickable HMBC and COSY grids, bonds, options, LUCY’s
  preprocessing from the chemical shifts.
- Examples from the lecture and datasets of the PhD thesis; solution counts as with LSD.
- The original explorer as the “Bond matrix” view, with its bugs fixed (two heavy atoms, structures counted
  twice, lost hydrogen distributions, unrequested download).
- English and German.

## 1.0 (2026-01-05)

- Original WebLucy: bond matrix from the molecular formula, bond insertion by depth-first search, silent
  generation.
