# WebLucy

Structure elucidation from 2D NMR correlations in the browser — a teaching tool for cheminformatics.

**[Try WebLucy online](https://steinbeck.github.io/weblucy/)** · [α-pinene](https://steinbeck.github.io/weblucy/#lucy/alpha-pinen) · [butan-2-ol](https://steinbeck.github.io/weblucy/#lucy/butan-2-ol) · [bond matrix explorer](https://steinbeck.github.io/weblucy/#matrix)

WebLucy is a new implementation of **LUCY**, the structure elucidation program of Christoph Steinbeck's PhD thesis
(Bonn 1995) [1]. It reads the input format of **LSD** by Jean-Marc Nuzillard [2] and shows, step by step, how a
deterministic structure generator turns HSQC, HMBC and COSY correlations into a set of candidate structures.
The interface is in English; German is used for browsers set to German, via the toggle in the top bar, or with
`?lang=de` (e.g. <https://steinbeck.github.io/weblucy/?lang=de#lucy/butan-2-ol>).

## Two views

**LUCY** — the structure generator driven by correlations:

- Load an example, open an LSD file, or start a dataset from a molecular formula.
- Edit the data the way the 1995 program did: atom table (element, hybridisation, H count, δC, "bound to a
  heteroatom"), HSQC table, clickable HMBC and COSY grids, preset bonds, options (smallest ring, no
  heteroatom–heteroatom bonds, Bredt's rule, `ELIM` for ⁴J correlations). Everything is kept as LSD text.
- Step through the search: every HMBC signal is interpreted as ²J (direct bond) or ³J (one atom in between),
  rejected interpretations are shown with their reason, the bond matrix is coloured by where each bond came from
  (BOND ochre, COSY blue, HMBC red, depth-first search grey).
- Compute all solutions and browse them as numbered structure drawings, with duplicates grouped by canonical SMILES.

**Bond matrix** — the original WebLucy: from a molecular formula it fills the bond matrix bond by bond, without
spectroscopic data, and shows why a generator has to recognise duplicates.

## How the LUCY search works

The algorithm follows MOL, the structure generator module of LUCY (`MOL.C`, November 1995):

```
fix bonds from BOND and COSY
interpret(k):
    if all HMBC signals are interpreted: complete(); return
    for each interpretation of signal k:            # 2J: a-b,  3J: a-X-b for every X
        add its bonds; if no atom exceeds its valence: interpret(k + 1)
        remove its bonds
complete():                                          # depth-first search with backtracking
    fill the free cells of the lower triangle column by column with 0 or 1;
    cut a branch when an atom gets too many bonds or can no longer reach its valence
    at the end: connected? all correlations satisfied? ring sizes? then distribute the
    double/triple bonds over the sp2/sp atoms and report the structure
```

Like MOL, WebLucy works on the skeleton of single bonds: an sp² atom has one bond less to give, an sp atom two.
Improvements over 1995: duplicates are recognised by canonical SMILES (LUCY's Morgan numbers ignored element and
H count), multiple bonds are actually distributed, signals already satisfied are not re-interpreted, identical
partial matrices are completed once, and Bredt's rule and `ELIM` work as in LSD.

On all teaching examples and on ten datasets of the 1995 thesis, WebLucy finds the same constitutions as LSD.
WebLucy takes path lengths literally where LSD couples them to `ELIM`; see the About page in the app.

## Real datasets from the Ailsa benchmark

Besides the teaching examples and the LUCY datasets of the 1995 thesis, WebLucy offers 138 real datasets of organic
compounds from [nmrXiv](https://nmrxiv.org). Their LSD input files were written by the language-model agents of
[Ailsa](https://github.com/steinbeck/ailsa) while solving the datasets blind; they come from the
[Ailsa benchmark explorer](https://steinbeck.github.io/ailsa-benchmark/) (CC BY 4.0). Included are the cases in
which the published structure is among the solutions and WebLucy finds all solutions within ten seconds (median
0.1 s). The published structure is shown only on request. Spectra and structures belong to the linked nmrXiv
records; work that uses the data should cite LSD and Ailsa. `tools/import-benchmark.py` rebuilds
`examples/benchmark/` from a clone of the explorer.

## Supported LSD commands

`MULT`, `HSQC`/`HMQC`, `HMBC` (with path lengths and atom groups), `COSY`, `BOND`, `ELIM`, `SHIX`, `SHIH`,
atom lists (`LIST`, `ELEM`, `HETE`, `CARB`, `SP2`, `SP3`, `SP`, `QUAT`, `CH`, `CH2`, `CH3`, `FULL`), `PROP`,
`BRUL`, and the ring filters `DEFF Fn "Filters/ringN"` with `FEXP "NOT F1 AND …"`. Other substructure filters are
reported and ignored.

## Running locally

WebLucy is a static page without build step. Serve the folder over HTTP (WebAssembly and the examples need it):

```bash
python3 -m http.server 8000
```

and open <http://localhost:8000>. Tests run with Node 20 or newer:

```bash
node --test tests/
```

## Layout

| Path | Content |
|---|---|
| `js/lucy-core.js` | LSD reader/writer, LUCY generator, SMILES writer (browser and Node) |
| `js/lucy-ui.js` | the LUCY view |
| `js/explorer.js` | the bond matrix view |
| `js/depict.js` | drawing and canonical SMILES with RDKit.js |
| `examples/` | teaching examples and the LUCY test datasets of the 1995 thesis |
| `tests/` | Node tests, including comparisons with LSD |
| `docs/PLAN.md` | development plan (German) |

## References

[1] C. Steinbeck, LUCY — A Program for Structure Elucidation from NMR Correlation Experiments.
*Angew. Chem. Int. Ed. Engl.* 1996, 35, 1984–1986. [doi:10.1002/anie.199619841](https://doi.org/10.1002/anie.199619841)

[2] J.-M. Nuzillard, G. Massiot, Logic for Structure Determination. *Tetrahedron* 1991, 47, 3655–3664.
LSD: <https://nuzillard.github.io/LSD/>

For exhaustive structure generation from a molecular formula see [Surge](https://github.com/StructureGenerator/surge).

## License

MIT, see [LICENSE](LICENSE). Bundled: [RDKit.js](https://www.rdkitjs.com/) (BSD 3-Clause), IBM Plex and Space
Grotesk fonts (SIL Open Font License).
