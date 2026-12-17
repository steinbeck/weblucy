/**
 * WebLucy: the bond matrix explorer (view "Bindungsmatrix", lecture MC 3.1.a, session 7).
 *
 * From a molecular formula the heavy atoms span an N x N bond matrix. A depth-first search with
 * backtracking fills the lower triangle column by column, (2,1), (3,1), ..., (N,1), (3,2), ...,
 * trying the bond orders 1, 2, 3, 0 (or 3, 2, 1, 0) in each cell as long as no atom exceeds its
 * free valence. Only when the last cell is set is the matrix checked: all valences satisfied and
 * the structure connected. The silent generation runs the same search over all hydrogen
 * distributions and counts how often each constitution comes out.
 *
 * The logic (Explorer.core) has no DOM and runs in Node; Explorer.mount(section) builds the view.
 * (c) 2025-2026 Christoph Steinbeck, MIT License.
 */
(function (root, factory) {
    const isNode = typeof module === 'object' && module.exports;
    const api = factory(isNode ? require('./lucy-core.js') : root.LucyCore);
    if (isNode) module.exports = api;
    else root.Explorer = api;
})(typeof self !== 'undefined' ? self : this, function (LucyCore) {
    'use strict';

    const clock = () => (typeof performance !== 'undefined' ? performance.now() : Date.now());

    // ================================================================== core (no DOM)

    /** Highest bond order per element as in the old WebLucy; otherwise min(3, valence). */
    const MAX_BOND = { Si: 2 };

    function elementInfo(sym) {
        const el = LucyCore.ELEMENTS[sym];
        if (!el || el.sym !== sym) return null;
        return { valence: el.valence, maxBond: Math.min(MAX_BOND[sym] || 3, el.valence) };
    }

    /** An error that carries an I18N key and its parameters. */
    function fail(key, params) {
        const e = new Error(`${key} ${JSON.stringify(params || {})}`);
        e.key = key;
        e.params = params || {};
        return e;
    }

    /**
     * Heavy atoms of a formula, in the order of the formula (atoms of one element stay together).
     * Every atom may carry at most valence - 1 hydrogens, so that it keeps a bond to the rest.
     */
    function buildAtoms(formula) {
        const text = String(formula === undefined || formula === null ? '' : formula).replace(/\s+/g, '');
        if (!text) throw fail('xp.err.empty');
        let counts;
        try { counts = LucyCore.parseFormula(text); } catch (e) { throw fail('xp.err.formula', { formula: text }); }
        const totalH = counts.H || 0;
        const atoms = [];
        for (const sym of Object.keys(counts)) {
            if (sym === 'H') continue;
            const info = elementInfo(sym);
            if (!info) throw fail('xp.err.element', { el: sym });
            for (let k = 0; k < counts[sym]; k++) {
                atoms.push({ sym, valence: info.valence, maxBond: info.maxBond, maxH: info.valence - 1 });
            }
        }
        if (atoms.length < 2) throw fail('xp.err.few');
        const maxH = atoms.reduce((s, a) => s + a.maxH, 0);
        if (totalH > maxH) throw fail('xp.err.manyH', { h: totalH, max: maxH });
        const free = atoms.reduce((s, a) => s + a.valence, 0) - totalH;
        return { formula: text, atoms, totalH, bondOrders: free / 2, parityOk: free % 2 === 0 };
    }

    const labels = atoms => atoms.map((a, k) => `${a.sym}${k + 1}`);

    /** Random hydrogen distribution: one H after the other to a random atom that can still take one. */
    function randomHDistribution(atoms, totalH, rand) {
        const rnd = rand || Math.random;
        const hs = atoms.map(() => 0);
        for (let left = totalH; left > 0; left--) {
            const open = [];
            atoms.forEach((a, k) => { if (hs[k] < a.maxH) open.push(k); });
            if (!open.length) break;
            hs[open[Math.floor(rnd() * open.length)]]++;
        }
        return hs;
    }

    /**
     * All hydrogen distributions up to swapping atoms of the same element. Before any bond is set,
     * atoms of one element are equivalent, so within each element the H counts are taken in
     * non-increasing order; across elements every combination is needed (the old WebLucy sorted
     * across element boundaries and lost tert-butanol, urea and carbonic acid).
     */
    function* hDistributions(atoms, totalH) {
        const n = atoms.length;
        const hs = new Array(n).fill(0);
        function* rec(i, left) {
            if (i === n) {
                if (left === 0) yield hs.slice();
                return;
            }
            const a = atoms[i];
            const samePrev = i > 0 && atoms[i - 1].sym === a.sym;
            const hi = Math.min(a.maxH, left, samePrev ? hs[i - 1] : Infinity);
            for (let x = hi; x >= 0; x--) {
                // what the atoms after i can still take: same element at most x each, others their own maxH
                let cap = 0;
                for (let k = i + 1; k < n; k++) {
                    cap += atoms[k].sym === a.sym ? Math.min(x, atoms[k].maxH) : atoms[k].maxH;
                }
                if (cap < left - x) break; // smaller x only makes it worse
                hs[i] = x;
                yield* rec(i + 1, left - x);
            }
        }
        yield* rec(0, totalH);
    }

    function countHDistributions(atoms, totalH) {
        let c = 0;
        for (const _ of hDistributions(atoms, totalH)) c++; // eslint-disable-line no-unused-vars
        return c;
    }

    /** Cells of the lower triangle as [row, column], 0-based, column by column: (1,0), (2,0), ..., (2,1), ... */
    function cellOrder(n) {
        const cells = [];
        for (let j = 0; j < n - 1; j++) for (let i = j + 1; i < n; i++) cells.push([i, j]);
        return cells;
    }

    function isConnected(n, cells, vals) {
        const adj = Array.from({ length: n }, () => []);
        for (let q = 0; q < cells.length; q++) {
            if (vals[q] > 0) {
                const [i, j] = cells[q];
                adj[i].push(j);
                adj[j].push(i);
            }
        }
        const seen = new Uint8Array(n);
        const stack = [0];
        seen[0] = 1;
        let count = 1;
        while (stack.length) {
            const u = stack.pop();
            for (const v of adj[u]) if (!seen[v]) { seen[v] = 1; count++; stack.push(v); }
        }
        return count === n;
    }

    /**
     * Depth-first search with backtracking over the cells of the lower triangle for one hydrogen
     * distribution. Each call of next() sets exactly one cell (a visible step):
     *   'deeper' - the next cell gets the first bond order of the sequence that fits,
     *   'next'   - the last cell gets the next bond order,
     *   'back'   - backtracking: an earlier cell gets its next bond order, the cells after it are cleared.
     * A filled matrix is judged only when its last cell is set (result: 'structure', 'incomplete'
     * or 'disconnected'); no structure is counted before that.
     * With prune: true, branches are cut as soon as a column is finished and its atom is not
     * saturated (as make_bond in LUCY's MOL.C). That finds the same structures with far fewer steps
     * and is used for the silent generation; the step mode shows the plain search.
     */
    function createSearch(atoms, hs, order, opts) {
        const prune = !!(opts && opts.prune);
        const n = atoms.length;
        const cells = cellOrder(n);
        const m = cells.length;
        const ci = cells.map(c => c[0]);
        const cj = cells.map(c => c[1]);
        const free = atoms.map((a, k) => a.valence - hs[k]);
        const maxB = cells.map(([i, j]) => Math.min(atoms[i].maxBond, atoms[j].maxBond));
        const colEnd = cells.map(([i]) => i === n - 1);
        const seq = order === 'desc' ? [3, 2, 1, 0] : [1, 2, 3, 0];
        const vals = new Int8Array(m).fill(-1);
        const idx = new Int8Array(m).fill(-1);
        const sum = new Int16Array(n);
        let p = -1;
        let done = m === 0;
        let lastKind = null;

        function fits(q, v) {
            const i = ci[q], j = cj[q];
            if (v > 0) {
                if (v > maxB[q]) return false;
                if (sum[i] + v > free[i] || sum[j] + v > free[j]) return false;
            }
            if (prune && colEnd[q]) {
                if (sum[j] + v !== free[j]) return false;
                if (q === m - 1 && sum[i] + v !== free[i]) return false;
            }
            return true;
        }

        /** Set the next cell; false when the search is exhausted. */
        function advance() {
            if (done) return false;
            let q, kind;
            if (p < m - 1) { q = p + 1; idx[q] = -1; kind = 'deeper'; } else { q = p; kind = 'next'; }
            for (;;) {
                const old = vals[q];
                if (old > 0) { sum[ci[q]] -= old; sum[cj[q]] -= old; }
                vals[q] = -1;
                let k = idx[q] + 1;
                while (k < 4 && !fits(q, seq[k])) k++;
                if (k < 4) {
                    const v = seq[k];
                    idx[q] = k;
                    vals[q] = v;
                    if (v > 0) { sum[ci[q]] += v; sum[cj[q]] += v; }
                    p = q;
                    lastKind = kind;
                    return true;
                }
                idx[q] = -1;
                q--;
                if (q < 0) { done = true; p = -1; return false; }
                kind = 'back';
            }
        }

        function leafResult() {
            for (let k = 0; k < n; k++) if (sum[k] !== free[k]) return 'incomplete';
            return isConnected(n, cells, vals) ? 'structure' : 'disconnected';
        }

        function next() {
            if (!advance()) return null;
            const q = p;
            return {
                cell: q, i: ci[q], j: cj[q], value: vals[q], kind: lastKind,
                result: q === m - 1 ? leafResult() : null
            };
        }

        /** Run until the next structure ('structure'), the end ('done') or maxSteps steps ('budget'). */
        function run(maxSteps) {
            for (let s = 0; s < maxSteps; s++) {
                if (!advance()) return 'done';
                if (p === m - 1 && leafResult() === 'structure') return 'structure';
            }
            return 'budget';
        }

        function structure() {
            const sAtoms = atoms.map((a, k) => ({ sym: a.sym, h: hs[k], charge: 0, id: k + 1 }));
            const bonds = [];
            for (let q = 0; q < m; q++) if (vals[q] > 0) bonds.push([ci[q], cj[q], vals[q]]);
            return { atoms: sAtoms, bonds };
        }

        return {
            cells, free, vals, sum, next, run, structure,
            smiles: () => { const s = structure(); return LucyCore.toSmiles(s.atoms, s.bonds); },
            get position() { return p; },
            get exhausted() { return done; }
        };
    }

    /**
     * Step mode with a history: back() and forward() move through the steps already made and
     * replay them; only a forward() at the newest step advances the search. So stepping back and
     * forward again never counts a structure twice.
     */
    function createStepper(atoms, hs, order, opts) {
        const o = Object.assign({ historyLimit: 20000 }, opts || {});
        const search = createSearch(atoms, hs, order, { prune: false });
        const m = search.cells.length;
        const history = [{
            step: 0, vals: new Int8Array(m).fill(-1), cell: -1, value: null, kind: 'start',
            result: null, count: 0, structure: -1
        }];
        const structures = [];
        let cursor = 0;
        let exhausted = false;

        function forward() {
            if (cursor < history.length - 1) {
                cursor++;
                return history[cursor];
            }
            if (exhausted) return null;
            const ev = search.next();
            if (!ev) { exhausted = true; return null; }
            const prev = history[history.length - 1];
            let count = prev.count;
            let sIndex = prev.structure;
            if (ev.result === 'structure') {
                const s = search.structure();
                count++;
                structures.push({ no: count, atoms: s.atoms, bonds: s.bonds, smiles: LucyCore.toSmiles(s.atoms, s.bonds), step: prev.step + 1 });
                sIndex = structures.length - 1;
            }
            history.push({
                step: prev.step + 1, vals: search.vals.slice(), cell: ev.cell, value: ev.value,
                kind: ev.kind, result: ev.result, count, structure: sIndex
            });
            if (history.length > o.historyLimit) history.splice(0, history.length - o.historyLimit);
            cursor = history.length - 1;
            return history[cursor];
        }

        function back() {
            if (cursor === 0) return null;
            cursor--;
            return history[cursor];
        }

        return {
            cells: search.cells, free: search.free, hs: hs.slice(), order, structures,
            forward, back,
            get current() { return history[cursor]; },
            get atEnd() { return cursor === history.length - 1; },
            get canBack() { return cursor > 0; },
            get exhausted() { return exhausted; },
            get newest() { return history[history.length - 1]; },
            get found() { return history[history.length - 1].count; }
        };
    }

    /**
     * Silent generation over all hydrogen distributions, in slices: work(budgetMs, onStructure)
     * computes for about budgetMs and returns true when everything is done. onStructure(smiles, hs)
     * is called for every structure, duplicates included.
     */
    function createSilentRun(atoms, totalH, order) {
        const dists = hDistributions(atoms, totalH);
        const stats = { hDistributions: 0, withStructures: 0, structures: 0, done: false };
        let search = null;
        let hsCur = null;
        let found = 0;
        function work(budgetMs, onStructure) {
            if (stats.done) return true;
            const t0 = clock();
            for (;;) {
                if (!search) {
                    const r = dists.next();
                    if (r.done) { stats.done = true; return true; }
                    hsCur = r.value;
                    stats.hDistributions++;
                    found = 0;
                    search = createSearch(atoms, hsCur, order, { prune: true });
                }
                const res = search.run(4096);
                if (res === 'structure') {
                    stats.structures++;
                    found++;
                    if (onStructure) onStructure(search.smiles(), hsCur);
                } else if (res === 'done') {
                    if (found) stats.withStructures++;
                    search = null;
                }
                if (clock() - t0 >= budgetMs) return false;
            }
        }
        return { stats, work };
    }

    /** Silent generation in one go (tests, Node). */
    function generateAll(atoms, totalH, order) {
        const run = createSilentRun(atoms, totalH, order);
        const smiles = [];
        run.work(Infinity, s => smiles.push(s));
        return { smiles, hDistributions: run.stats.hDistributions, withStructures: run.stats.withStructures };
    }

    /**
     * Counts structures by canonical SMILES. canonicalFn(smiles) returns the canonical form or null;
     * without canonicalFn the distinct structures cannot be told apart (distinct = null).
     */
    function createTally(canonicalFn) {
        const cache = new Map();
        const byKey = new Map();
        let total = 0;
        let unreadable = 0;
        function add(smiles) {
            total++;
            if (!canonicalFn) return;
            let c = cache.get(smiles);
            if (c === undefined) {
                c = canonicalFn(smiles) || null;
                cache.set(smiles, c);
            }
            const key = c || 'raw:' + smiles;
            let e = byKey.get(key);
            if (!e) {
                e = { smiles: c || smiles, canonical: !!c, count: 0, first: smiles };
                byKey.set(key, e);
                if (!c) unreadable++;
            }
            e.count++;
        }
        return {
            add,
            get total() { return total; },
            get distinct() { return canonicalFn ? byKey.size : null; },
            get unreadable() { return unreadable; },
            entries: () => [...byKey.values()]
        };
    }

    const core = {
        MAX_BOND, elementInfo, buildAtoms, labels, randomHDistribution, hDistributions,
        countHDistributions, cellOrder, isConnected, createSearch, createStepper,
        createSilentRun, generateAll, createTally
    };

    // ================================================================== texts

    const TEXTS = {
        'xp.title': ['Bindungsmatrix', 'Bond matrix'],
        'xp.intro': [
            'Aus der Summenformel entsteht die Bindungsmatrix der Schweratome. Eine Tiefensuche mit Rücksprung belegt die untere Dreiecksmatrix Spalte für Spalte mit den Bindungsordnungen 1, 2, 3 und 0, solange kein Atom mehr Bindungen erhält, als ihm nach Abzug seiner Wasserstoffatome bleiben. Erst wenn die letzte Zelle belegt ist, wird geprüft, ob alle Valenzen erfüllt sind und die Struktur zusammenhängt. Die Schritte gelten für die Wasserstoffverteilung in der Tabelle; die stille Erzeugung durchläuft alle Wasserstoffverteilungen.',
            'The molecular formula gives the bond matrix of the heavy atoms. A depth-first search with backtracking fills the lower triangle column by column with the bond orders 1, 2, 3 and 0, as long as no atom gets more bonds than it has left after its hydrogens. Only when the last cell is set is the matrix checked: all valences satisfied and the structure connected. The steps use the hydrogen distribution in the table; the silent generation runs through all hydrogen distributions.'
        ],
        'xp.formula': ['Summenformel', 'Molecular formula'],
        'xp.formulaPh': ['z. B. C4H10O', 'e.g. C4H10O'],
        'xp.create': ['Matrix anlegen', 'Create matrix'],
        'xp.reset': ['Zurücksetzen', 'Reset'],
        'xp.resetTitle': ['Zur leeren Matrix zurück, Zähler auf null', 'Back to the empty matrix, counter to zero'],
        'xp.back': ['← Zurück', '← Back'],
        'xp.forward': ['Vorwärts →', 'Forward →'],
        'xp.auto': ['Automatisch', 'Auto step'],
        'xp.stop': ['Stopp', 'Stop'],
        'xp.speedLabel': ['Tempo', 'Speed'],
        'xp.speed.slow': ['langsam', 'slow'],
        'xp.speed.medium': ['mittel', 'medium'],
        'xp.speed.fast': ['schnell', 'fast'],
        'xp.speed.vfast': ['sehr schnell', 'very fast'],
        'xp.orderLabel': ['Reihenfolge', 'Order'],
        'xp.orderTitle': ['Reihenfolge der Bindungsordnungen je Zelle; 0 (keine Bindung) kommt zuletzt', 'Order of the bond orders in each cell; 0 (no bond) comes last'],
        'xp.silent': ['Stille Erzeugung', 'Silent generation'],
        'xp.silentTitle': ['Alle Strukturen über alle Wasserstoffverteilungen erzeugen, ohne Einzelschritte', 'Generate all structures over all hydrogen distributions, without single steps'],
        'xp.matrixHead': ['Bindungsmatrix', 'Bond matrix'],
        'xp.matrixEmpty': ['Geben Sie eine Summenformel ein und klicken Sie auf „Matrix anlegen“.', 'Enter a molecular formula and click “Create matrix”.'],
        'xp.leg.unset': ['noch nicht belegt', 'not yet set'],
        'xp.leg.b0': ['keine Bindung', 'no bond'],
        'xp.leg.b1': ['Einfachbindung', 'single bond'],
        'xp.leg.b2': ['Doppelbindung', 'double bond'],
        'xp.leg.b3': ['Dreifachbindung', 'triple bond'],
        'xp.leg.cur': ['aktuelle Zelle', 'current cell'],
        'xp.atomsHead': ['Wasserstoffverteilung', 'Hydrogen distribution'],
        'xp.atomsHint': ['H-Zahlen je Atom änderbar; geprüft wird beim Start.', 'H counts can be changed per atom; checked at the start.'],
        'xp.redistribute': ['Neu verteilen', 'Redistribute'],
        'xp.redistributeTitle': ['Wasserstoffatome zufällig neu verteilen', 'Distribute the hydrogens again at random'],
        'xp.col.atom': ['Atom', 'Atom'],
        'xp.col.valence': ['Valenz', 'Valence'],
        'xp.col.h': ['H', 'H'],
        'xp.col.sum': ['Bindungen', 'Bonds'],
        'xp.col.free': ['frei', 'free'],
        'xp.col.sumTitle': ['Summe der Bindungsordnungen in der Matrix', 'Sum of the bond orders in the matrix'],
        'xp.col.freeTitle': ['Valenz minus H minus Bindungen', 'Valence minus H minus bonds'],
        'xp.hsum': ['Summe H: {sum} (Summenformel: {total})', 'Sum of H: {sum} (formula: {total})'],
        'xp.bondOrders': ['Summe der Bindungsordnungen zwischen Schweratomen: {n}', 'Sum of bond orders between heavy atoms: {n}'],
        'xp.structHead': ['Struktur', 'Structure'],
        'xp.structCount': ['{n} gefunden', '{n} found'],
        'xp.structNone': ['Noch keine Struktur gefunden.', 'No structure found yet.'],
        'xp.structNo': ['Struktur Nr. {n}', 'Structure no. {n}'],
        'xp.drawLoading': ['Zeichnung wird geladen …', 'Loading drawing …'],
        'xp.drawFailed': ['Keine Zeichnung: RDKit.js ist nicht geladen.', 'No drawing: RDKit.js is not loaded.'],
        'xp.step0': ['Schritt 0: leere Matrix. „Vorwärts“ setzt die erste Zelle.', 'Step 0: empty matrix. “Forward” sets the first cell.'],
        'xp.step.deeper': ['Schritt {n}: {a}–{b} erhält Bindungsordnung {v}', 'Step {n}: {a}–{b} gets bond order {v}'],
        'xp.step.next': ['Schritt {n}: {a}–{b} erhält die nächste Bindungsordnung, {v}', 'Step {n}: {a}–{b} gets the next bond order, {v}'],
        'xp.step.back': ['Schritt {n}: Rücksprung zu {a}–{b}, Bindungsordnung {v}', 'Step {n}: backtrack to {a}–{b}, bond order {v}'],
        'xp.leaf.structure': ['Matrix voll: Struktur Nr. {n} gefunden.', 'Matrix complete: structure no. {n} found.'],
        'xp.leaf.incomplete': ['Matrix voll: Valenzen nicht erfüllt.', 'Matrix complete: valences not satisfied.'],
        'xp.leaf.disconnected': ['Matrix voll: Valenzen erfüllt, aber die Struktur zerfällt in Bruchstücke.', 'Matrix complete: valences satisfied, but the structure falls apart into fragments.'],
        'xp.replay': ['(Verlauf: Schritt {k} von {m})', '(history: step {k} of {m})'],
        'xp.created': ['{n}×{n}-Bindungsmatrix für {formula} angelegt, Wasserstoffatome zufällig verteilt.', '{n}×{n} bond matrix for {formula} created, hydrogens distributed at random.'],
        'xp.parity': ['Die Summenformel {formula} lässt eine ungerade Zahl freier Valenzen; damit ist keine Struktur möglich.', 'The formula {formula} leaves an odd number of free valences; no structure is possible.'],
        'xp.hValid': ['Wasserstoffverteilung stimmt.', 'Hydrogen distribution is valid.'],
        'xp.hMismatch': ['Summe der H-Zahlen ist {sum}, die Summenformel verlangt {total}. Bitte vor dem Start anpassen.', 'The H counts add up to {sum}, the formula requires {total}. Please adjust before starting.'],
        'xp.hMismatchStart': ['Start nicht möglich: Die H-Zahlen ergeben {sum}, die Summenformel verlangt {total}.', 'Cannot start: the H counts add up to {sum}, the formula requires {total}.'],
        'xp.hRange': ['{atom} kann 0 bis {max} Wasserstoffatome tragen.', '{atom} can carry 0 to {max} hydrogens.'],
        'xp.redistributed': ['Wasserstoffatome neu verteilt, Matrix zurückgesetzt.', 'Hydrogens redistributed, matrix reset.'],
        'xp.exhausted': ['Alle Belegungen der Matrix für diese Wasserstoffverteilung durchlaufen: {n} Strukturen.', 'All fillings of the matrix for this hydrogen distribution explored: {n} structures.'],
        'xp.resetDone': ['Matrix zurückgesetzt.', 'Matrix reset.'],
        'xp.orderChanged': ['Reihenfolge geändert, Matrix zurückgesetzt.', 'Order changed, matrix reset.'],
        'xp.err.empty': ['Bitte geben Sie eine Summenformel ein.', 'Please enter a molecular formula.'],
        'xp.err.formula': ['Die Summenformel „{formula}“ lässt sich nicht lesen.', 'Cannot read the molecular formula “{formula}”.'],
        'xp.err.element': ['Unbekanntes Element: {el}', 'Unknown element: {el}'],
        'xp.err.few': ['Für eine Bindungsmatrix braucht es mindestens zwei Schweratome.', 'A bond matrix needs at least two heavy atoms.'],
        'xp.err.manyH': ['Zu viele Wasserstoffatome: {h}; diese Schweratome tragen höchstens {max}.', 'Too many hydrogens: {h}; these heavy atoms carry at most {max}.'],
        'xp.silentHead': ['Stille Erzeugung', 'Silent generation'],
        'xp.silentLoading': ['RDKit.js wird geladen …', 'Loading RDKit.js …'],
        'xp.silentRunning': ['Rechne … Wasserstoffverteilung {k} von {total}', 'Computing … hydrogen distribution {k} of {total}'],
        'xp.abort': ['Abbrechen', 'Abort'],
        'xp.k.generated': ['erzeugt (mit Duplikaten)', 'generated (with duplicates)'],
        'xp.k.distinct': ['verschieden (kanonisch)', 'distinct (canonical)'],
        'xp.k.hdist': ['Wasserstoffverteilungen', 'hydrogen distributions'],
        'xp.k.time': ['Rechenzeit', 'computing time'],
        'xp.hdistWith': ['{k} mit Struktur', '{k} with a structure'],
        'xp.seconds': ['{s} s', '{s} s'],
        'xp.ms': ['{ms} ms', '{ms} ms'],
        'xp.silentDone': ['{formula}: {gen} Strukturen erzeugt, davon {dist} verschieden, aus {hd} Wasserstoffverteilungen.', '{formula}: {gen} structures generated, {dist} of them distinct, from {hd} hydrogen distributions.'],
        'xp.silentAborted': ['{formula}: abgebrochen nach {hd} von {total} Wasserstoffverteilungen; bis dahin {gen} Strukturen erzeugt, davon {dist} verschieden.', '{formula}: aborted after {hd} of {total} hydrogen distributions; {gen} structures generated so far, {dist} of them distinct.'],
        'xp.silentNone': ['{formula}: keine Struktur gefunden ({hd} Wasserstoffverteilungen).', '{formula}: no structure found ({hd} hydrogen distributions).'],
        'xp.silentNote': ['Dieselbe Struktur entsteht mehrfach, weil sich die Atome eines Elements vertauschen lassen, ohne dass sich die Struktur ändert. Erst der Vergleich der kanonischen SMILES zeigt, welche Strukturen verschieden sind. Die Zahl oben rechts auf jeder Karte sagt, wie oft die Struktur erzeugt wurde.', 'The same structure comes out several times, because atoms of one element can be swapped without changing the structure. Only comparing canonical SMILES shows which structures are distinct. The number at the top right of each card says how often the structure was generated.'],
        'xp.noCanon': ['Ohne RDKit.js keine kanonischen SMILES: Die Zahl der verschiedenen Strukturen lässt sich nicht bestimmen.', 'Without RDKit.js there are no canonical SMILES: the number of distinct structures cannot be determined.'],
        'xp.unreadable': ['{n} SMILES konnte RDKit.js nicht lesen; sie werden einzeln gezählt.', 'RDKit.js could not read {n} SMILES; they are counted separately.'],
        'xp.download': ['SMILES herunterladen', 'Download SMILES'],
        'xp.downloadTitle': ['Alle erzeugten SMILES mit Duplikaten als Textdatei, eine pro Zeile', 'All generated SMILES including duplicates as a text file, one per line'],
        'xp.galleryCap': ['Gezeigt werden die ersten {k} von {n} verschiedenen Strukturen.', 'Showing the first {k} of {n} distinct structures.'],
        'xp.timesTitle': ['so oft erzeugt', 'times generated']
    };

    if (typeof I18N !== 'undefined') I18N.add(TEXTS);

    // ================================================================== view

    const SPEEDS = [[500, 'xp.speed.slow'], [250, 'xp.speed.medium'], [100, 'xp.speed.fast'], [50, 'xp.speed.vfast']];
    const DEFAULT_SPEED = 100;
    const CHUNK_MS = 30;
    const GALLERY_MAX = 400;
    const mounted = new WeakMap();

    function mount(section) {
        if (mounted.has(section)) return mounted.get(section);
        const hasI18N = typeof I18N !== 'undefined';
        if (hasI18N) I18N.add(TEXTS);
        const t = (key, params) => (hasI18N ? I18N.t(key, params) : key);
        const num = (x, digits) => (hasI18N && I18N.num ? I18N.num(x, digits) : String(x));
        const doc = section.ownerDocument || document;
        const hasDepict = typeof Depict !== 'undefined';

        const PROPS = new Set(['id', 'type', 'value', 'title', 'placeholder', 'disabled', 'hidden', 'selected', 'min', 'max', 'step', 'spellcheck', 'autocomplete', 'href', 'download']);
        function h(tag, props, ...kids) {
            const el = doc.createElement(tag);
            for (const [k, v] of Object.entries(props || {})) {
                if (v === undefined || v === null) continue;
                if (k === 'class') el.className = v;
                else if (k === 'text') el.textContent = v;
                else if (k === 'i18n') { el.setAttribute('data-i18n', v); el.textContent = t(v); }
                else if (k === 'i18nTitle') { el.setAttribute('data-i18n-title', v); el.title = t(v); }
                else if (k === 'for') el.htmlFor = v;
                else if (k.startsWith('on')) el.addEventListener(k.slice(2), v);
                else if (PROPS.has(k)) el[k] = v;
                else el.setAttribute(k, v);
            }
            for (const c of kids.flat()) {
                if (c === null || c === undefined || c === false) continue;
                el.appendChild(typeof c === 'string' ? doc.createTextNode(c) : c);
            }
            return el;
        }
        const setKey = (el, key) => { el.setAttribute('data-i18n', key); el.textContent = t(key); };

        // ---------------------------------------------------------- state
        let model = null;        // result of buildAtoms
        let hs = [];             // editable hydrogen distribution
        let names = [];          // atom labels C1, C2, ...
        let cellIndex = null;    // cellIndex[i][j] -> position in the cell order (i > j)
        let stepper = null;      // created at the first step
        let order = 'asc';
        let timer = null;        // auto step
        let status = null;       // {key, params, type}
        let silent = null;       // the current or last silent generation
        let depictState = !hasDepict ? 'failed' : (Depict.isReady() ? 'ready' : 'loading');
        const svgCache = new Map();
        let atomRows = [];

        // ---------------------------------------------------------- layout
        const ui = {};
        ui.formula = h('input', { id: 'xp-formula', type: 'text', value: 'C4H10O', spellcheck: false, autocomplete: 'off', placeholder: t('xp.formulaPh'), 'data-i18n-placeholder': 'xp.formulaPh', class: 'xp-formula' });
        ui.create = h('button', { class: 'btn primary', type: 'submit', i18n: 'xp.create' });
        ui.form = h('form', { class: 'row xp-form', onsubmit: e => { e.preventDefault(); createMatrix(); } },
            h('label', { for: 'xp-formula', i18n: 'xp.formula' }), ui.formula, ui.create);

        ui.reset = h('button', { class: 'btn', type: 'button', i18n: 'xp.reset', i18nTitle: 'xp.resetTitle', onclick: () => { resetRun(); setStatus('xp.resetDone', null, ''); } });
        ui.back = h('button', { class: 'btn', type: 'button', i18n: 'xp.back', onclick: stepBack });
        ui.forward = h('button', { class: 'btn primary', type: 'button', i18n: 'xp.forward', onclick: () => { stopAuto(); stepForward(); } });
        ui.auto = h('button', { class: 'btn', type: 'button', i18n: 'xp.auto', onclick: toggleAuto });
        ui.speed = h('select', { id: 'xp-speed', onchange: () => { if (timer) { stopAuto(); startAuto(); } } },
            SPEEDS.map(([ms, key]) => h('option', { value: String(ms), i18n: key, selected: ms === DEFAULT_SPEED })));
        ui.order = h('select', { id: 'xp-order', i18nTitle: 'xp.orderTitle', onchange: orderChanged },
            h('option', { value: 'asc', text: '1 → 2 → 3' }), h('option', { value: 'desc', text: '3 → 2 → 1' }));
        ui.silent = h('button', { class: 'btn', type: 'button', i18n: 'xp.silent', i18nTitle: 'xp.silentTitle', onclick: startSilent });
        ui.stepText = h('span', { class: 'xp-step-text' });
        ui.leaf = h('span', { class: 'leaf' });
        ui.replay = h('span', { class: 'replay' });
        ui.step = h('div', { class: 'xp-step', 'aria-live': 'polite' }, ui.stepText, ui.leaf, ui.replay);

        ui.matrix = h('div', { class: 'xp-matrix-wrap' });
        const swatch = (cls, key, sample) => h('span', null, h('i', { class: 'xm-sw ' + cls, text: sample }), h('span', { i18n: key }));
        ui.legend = h('div', { class: 'legend xp-legend' },
            swatch('unset', 'xp.leg.unset', '·'), swatch('b0', 'xp.leg.b0', '0'), swatch('b1', 'xp.leg.b1', '1'),
            swatch('b2', 'xp.leg.b2', '2'), swatch('b3', 'xp.leg.b3', '3'), swatch('cur', 'xp.leg.cur', ''));

        ui.atoms = h('div', { class: 'xp-atoms scroll-x' });
        ui.hsum = h('div', { class: 'xp-sum' });
        ui.bondOrders = h('div', { class: 'xp-sum muted' });
        ui.redistribute = h('button', { class: 'btn small', type: 'button', i18n: 'xp.redistribute', i18nTitle: 'xp.redistributeTitle', onclick: redistribute });
        ui.status = h('div', { class: 'status xp-status', role: 'status', hidden: true });

        ui.structCount = h('span', { class: 'xp-count' });
        ui.pic = h('div', { class: 'xp-pic' });
        ui.structNo = h('div', { class: 'xp-struct-no' });
        ui.smiles = h('div', { class: 'xp-smiles mono' });
        ui.structPanel = h('div', { class: 'panel xp-structure-panel' },
            h('div', { class: 'panel-head' }, h('h2', { i18n: 'xp.structHead' }), ui.structCount),
            ui.pic, ui.structNo, ui.smiles);

        ui.silentFormula = h('span', { class: 'hint mono' });
        ui.abort = h('button', { class: 'btn small danger', type: 'button', i18n: 'xp.abort', onclick: abortSilent, hidden: true });
        ui.download = h('button', { class: 'btn small', type: 'button', i18n: 'xp.download', i18nTitle: 'xp.downloadTitle', onclick: () => downloadSmiles(silent), hidden: true });
        ui.barFill = h('i');
        ui.bar = h('div', { class: 'xp-bar' }, ui.barFill);
        ui.progressText = h('div', { class: 'xp-progress-text small muted' });
        ui.progress = h('div', { class: 'xp-progress' }, ui.progressText, ui.bar);
        const counter = (key) => {
            const v = h('div', { class: 'v', text: '–' });
            const k = h('div', { class: 'k', i18n: key });
            const sub = h('div', { class: 'k xp-sub' });
            return { el: h('div', { class: 'counter' }, v, k, sub), v, sub };
        };
        ui.cGen = counter('xp.k.generated');
        ui.cDist = counter('xp.k.distinct');
        ui.cHd = counter('xp.k.hdist');
        ui.cTime = counter('xp.k.time');
        ui.cDist.el.classList.add('hl');
        ui.silentMsg = h('div', { class: 'status xp-silent-msg', hidden: true });
        ui.silentNote = h('p', { class: 'hint small xp-silent-note', i18n: 'xp.silentNote', hidden: true });
        ui.galleryNote = h('p', { class: 'hint small', hidden: true });
        ui.gallery = h('div', { class: 'gallery xp-gallery' });
        ui.silentPanel = h('div', { class: 'panel xp-silent', hidden: true },
            h('div', { class: 'panel-head' }, h('h2', { i18n: 'xp.silentHead' }), ui.silentFormula, h('span', { class: 'grow' }), ui.abort, ui.download),
            ui.progress,
            h('div', { class: 'counters' }, ui.cGen.el, ui.cDist.el, ui.cHd.el, ui.cTime.el),
            ui.silentMsg, ui.silentNote, ui.galleryNote, ui.gallery);

        const view = h('div', { class: 'xp' },
            h('div', { class: 'panel xp-input' },
                h('div', { class: 'panel-head' }, h('h2', { i18n: 'xp.title' })),
                ui.form,
                h('p', { class: 'xp-intro', i18n: 'xp.intro' })),
            h('div', { class: 'panel xp-controls' },
                h('div', { class: 'row' },
                    ui.reset, ui.back, ui.forward, ui.auto,
                    h('span', { class: 'xp-sep' }),
                    h('label', { for: 'xp-speed', i18n: 'xp.speedLabel' }), ui.speed,
                    h('label', { for: 'xp-order', i18n: 'xp.orderLabel' }), ui.order,
                    h('span', { class: 'xp-sep' }),
                    ui.silent),
                ui.step),
            h('div', { class: 'xp-grid' },
                h('div', { class: 'panel xp-matrix-panel' },
                    h('div', { class: 'panel-head' }, h('h2', { i18n: 'xp.matrixHead' })),
                    ui.matrix, ui.legend),
                h('div', { class: 'panel xp-atoms-panel' },
                    h('div', { class: 'panel-head' }, h('h2', { i18n: 'xp.atomsHead' }), h('span', { class: 'grow' }), ui.redistribute),
                    h('p', { class: 'hint small xp-atoms-hint', i18n: 'xp.atomsHint' }),
                    ui.atoms, ui.hsum, ui.bondOrders, ui.status),
                ui.structPanel),
            ui.silentPanel);
        section.replaceChildren(view);

        // ---------------------------------------------------------- status and helpers
        function setStatus(key, params, type) {
            status = key ? { key, params: params || {}, type: type || '' } : null;
            renderStatus();
        }
        function renderStatus() {
            ui.status.hidden = !status;
            if (!status) return;
            ui.status.className = 'status xp-status' + (status.type ? ' ' + status.type : '');
            ui.status.textContent = t(status.key, status.params);
        }
        const hSum = () => hs.reduce((s, x) => s + x, 0);
        const running = () => !!timer;
        const silentRunning = () => !!(silent && silent.running);

        // ---------------------------------------------------------- matrix
        function createMatrix() {
            stopAuto();
            abortSilent();
            let m;
            try {
                m = core.buildAtoms(ui.formula.value);
            } catch (e) {
                if (!e.key) throw e;
                setStatus(e.key, e.params, 'error');
                return;
            }
            model = m;
            names = labels(m.atoms);
            const n = m.atoms.length;
            cellIndex = Array.from({ length: n }, () => new Array(n).fill(-1));
            cellOrder(n).forEach(([i, j], q) => { cellIndex[i][j] = q; cellIndex[j][i] = q; });
            hs = randomHDistribution(m.atoms, m.totalH);
            buildAtomsTable();
            stepper = null;
            svgCache.clear();
            if (m.parityOk) setStatus('xp.created', { n, formula: m.formula }, 'ok');
            else setStatus('xp.parity', { formula: m.formula }, 'warn');
            renderAll();
        }

        function resetRun() {
            stopAuto();
            stepper = null;
            svgCache.clear();
            renderAll();
        }

        function orderChanged() {
            order = ui.order.value === 'desc' ? 'desc' : 'asc';
            if (stepper) { resetRun(); setStatus('xp.orderChanged', null, ''); }
        }

        function redistribute() {
            if (!model) return;
            hs = randomHDistribution(model.atoms, model.totalH);
            resetRun();
            setStatus('xp.redistributed', null, 'ok');
        }

        function stepForward() {
            if (!model || silentRunning()) return false;
            if (!stepper) {
                const sum = hSum();
                if (sum !== model.totalH) {
                    setStatus('xp.hMismatchStart', { sum, total: model.totalH }, 'error');
                    stopAuto();
                    return false;
                }
                order = ui.order.value === 'desc' ? 'desc' : 'asc';
                stepper = createStepper(model.atoms, hs, order);
                svgCache.clear();
                setStatus(null);
            }
            const snap = stepper.forward();
            if (!snap || (stepper.atEnd && stepper.exhausted)) {
                stopAuto();
                setStatus('xp.exhausted', { n: stepper.found }, 'ok');
                renderAll();
                return false;
            }
            renderAll();
            return true;
        }

        function stepBack() {
            stopAuto();
            if (stepper && stepper.back()) {
                if (status && status.key === 'xp.exhausted') setStatus(null);
                renderAll();
            }
        }

        function toggleAuto() {
            if (timer) stopAuto();
            else startAuto();
        }

        function startAuto() {
            if (timer || !model) return;
            if (!stepForward()) return;
            const ms = parseInt(ui.speed.value, 10) || DEFAULT_SPEED;
            timer = setInterval(() => { if (!stepForward()) stopAuto(); }, ms);
            renderControls();
        }

        function stopAuto() {
            if (!timer) return;
            clearInterval(timer);
            timer = null;
            renderControls();
        }

        // ---------------------------------------------------------- rendering
        function renderAll() {
            renderMatrix();
            renderAtoms();
            renderStep();
            renderStructure();
            renderStatus();
            renderControls();
        }

        function renderControls() {
            const ex = !!(stepper && stepper.atEnd && stepper.exhausted);
            const busy = silentRunning();
            ui.reset.disabled = !model || busy;
            ui.back.disabled = !stepper || !stepper.canBack || busy;
            ui.forward.disabled = !model || running() || ex || busy;
            ui.auto.disabled = !model || (!running() && ex) || busy;
            setKey(ui.auto, running() ? 'xp.stop' : 'xp.auto');
            ui.auto.classList.toggle('primary', running());
            ui.redistribute.disabled = !model || busy;
            ui.silent.disabled = !model || busy;
            atomRows.forEach(r => { r.input.disabled = busy; });
        }

        function renderMatrix() {
            if (!model) {
                ui.matrix.replaceChildren(h('p', { class: 'empty', i18n: 'xp.matrixEmpty' }));
                return;
            }
            const n = model.atoms.length;
            const snap = stepper ? stepper.current : null;
            const vals = snap ? snap.vals : null;
            const cur = snap ? snap.cell : -1;
            const head = h('tr', null, h('th'), names.map(x => h('th', { scope: 'col', text: x })));
            const rows = [];
            for (let i = 0; i < n; i++) {
                const tds = [];
                for (let j = 0; j < n; j++) {
                    if (i === j) { tds.push(h('td', { class: 'diag', text: '–' })); continue; }
                    const q = cellIndex[i][j];
                    const v = vals ? vals[q] : -1;
                    let cls = v < 0 ? 'unset' : 'b' + v;
                    if (i < j) cls += ' up';
                    if (q === cur) cls += ' cur';
                    tds.push(h('td', { class: cls, text: v < 0 ? '·' : String(v) }));
                }
                rows.push(h('tr', null, h('th', { scope: 'row', text: names[i] }), tds));
            }
            ui.matrix.replaceChildren(h('table', { class: 'xm' }, h('thead', null, head), h('tbody', null, rows)));
        }

        function buildAtomsTable() {
            atomRows = model.atoms.map((a, k) => {
                const input = h('input', { type: 'number', min: '0', max: String(a.maxH), step: '1', value: String(hs[k]), 'aria-label': `H ${names[k]}` });
                input.addEventListener('change', () => changeH(k, input));
                const sum = h('td', { class: 'num' });
                const free = h('td', { class: 'num xp-free' });
                const tr = h('tr', null, h('td', { class: 'mono', text: names[k] }), h('td', { class: 'num', text: String(a.valence) }), h('td', { class: 'num' }, input), sum, free);
                return { tr, input, sum, free };
            });
            const th = (key, titleKey) => h('th', { class: key === 'xp.col.atom' ? '' : 'num', i18n: key, i18nTitle: titleKey });
            ui.atoms.replaceChildren(h('table', { class: 'data xp-atom-table' },
                h('thead', null, h('tr', null, th('xp.col.atom'), th('xp.col.valence'), th('xp.col.h'), th('xp.col.sum', 'xp.col.sumTitle'), th('xp.col.free', 'xp.col.freeTitle'))),
                h('tbody', null, atomRows.map(r => r.tr))));
        }

        function changeH(k, input) {
            const a = model.atoms[k];
            const raw = String(input.value).trim();
            const v = raw === '' ? NaN : Number(raw);
            if (!Number.isInteger(v) || v < 0 || v > a.maxH) {
                input.value = String(hs[k]);
                setStatus('xp.hRange', { atom: names[k], max: a.maxH }, 'warn');
                return;
            }
            hs[k] = v;
            resetRun();
            const sum = hSum();
            if (sum === model.totalH) setStatus('xp.hValid', null, 'ok');
            else setStatus('xp.hMismatch', { sum, total: model.totalH }, 'warn');
        }

        function renderAtoms() {
            if (!model) {
                ui.atoms.replaceChildren();
                ui.hsum.textContent = '';
                ui.bondOrders.textContent = '';
                return;
            }
            const n = model.atoms.length;
            const snap = stepper ? stepper.current : null;
            const bsum = new Array(n).fill(0);
            if (snap) {
                const cells = stepper.cells;
                for (let q = 0; q < cells.length; q++) {
                    const v = snap.vals[q];
                    if (v > 0) { bsum[cells[q][0]] += v; bsum[cells[q][1]] += v; }
                }
            }
            atomRows.forEach((r, k) => {
                if (String(r.input.value) !== String(hs[k])) r.input.value = String(hs[k]);
                const free = model.atoms[k].valence - hs[k] - bsum[k];
                r.sum.textContent = String(bsum[k]);
                r.free.textContent = String(free);
                r.free.classList.toggle('zero', free === 0);
            });
            const sum = hSum();
            ui.hsum.textContent = t('xp.hsum', { sum, total: model.totalH });
            ui.hsum.classList.toggle('bad', sum !== model.totalH);
            const orders = (model.atoms.reduce((s, a) => s + a.valence, 0) - sum) / 2;
            ui.bondOrders.textContent = t('xp.bondOrders', { n: num(orders) });
        }

        function renderStep() {
            const snap = stepper ? stepper.current : null;
            ui.leaf.textContent = '';
            ui.leaf.className = 'leaf';
            ui.replay.textContent = '';
            if (!model) { ui.stepText.textContent = ''; return; }
            if (!snap || snap.kind === 'start') { ui.stepText.textContent = t('xp.step0'); }
            else {
                const [i, j] = stepper.cells[snap.cell];
                ui.stepText.textContent = t('xp.step.' + snap.kind, { n: snap.step, a: names[i], b: names[j], v: snap.value });
                if (snap.result) {
                    ui.leaf.textContent = t('xp.leaf.' + snap.result, { n: snap.count });
                    ui.leaf.classList.add(snap.result);
                }
            }
            if (stepper && !stepper.atEnd) ui.replay.textContent = t('xp.replay', { k: snap.step, m: stepper.newest.step });
        }

        function structureSvg(s, key) {
            if (svgCache.has(key)) return svgCache.get(key);
            let svg = null;
            try { svg = Depict.structureSvg(s.atoms, s.bonds, { numbers: true, width: 340, height: 260 }); } catch (e) { svg = null; }
            svgCache.set(key, svg);
            return svg;
        }

        function renderStructure() {
            const snap = stepper ? stepper.current : null;
            const count = snap ? snap.count : 0;
            ui.structCount.textContent = model ? t('xp.structCount', { n: count }) : '';
            ui.structPanel.classList.toggle('hit', !!(snap && snap.result === 'structure'));
            if (!snap || snap.structure < 0) {
                ui.pic.replaceChildren(h('p', { class: 'xp-pic-msg', i18n: 'xp.structNone' }));
                ui.structNo.textContent = '';
                ui.smiles.textContent = '';
                return;
            }
            const s = stepper.structures[snap.structure];
            ui.structNo.textContent = t('xp.structNo', { n: s.no });
            ui.smiles.textContent = s.smiles;
            if (depictState === 'ready') {
                const svg = structureSvg(s, snap.structure);
                if (svg) ui.pic.innerHTML = svg;
                else ui.pic.replaceChildren(h('p', { class: 'xp-pic-msg', i18n: 'xp.drawFailed' }));
            } else {
                ui.pic.replaceChildren(h('p', { class: 'xp-pic-msg', i18n: depictState === 'loading' ? 'xp.drawLoading' : 'xp.drawFailed' }));
            }
        }

        // ---------------------------------------------------------- silent generation
        async function startSilent() {
            if (!model || silentRunning()) return;
            stopAuto();
            const m = model;
            const run = {
                formula: m.formula, running: true, aborted: false, loading: false,
                total: countHDistributions(m.atoms, m.totalH),
                runner: createSilentRun(m.atoms, m.totalH, ui.order.value === 'desc' ? 'desc' : 'asc'),
                tally: null, smiles: [], timer: null, t0: 0, elapsed: 0
            };
            silent = run;
            ui.silentPanel.hidden = false;
            ui.gallery.replaceChildren();
            if (depictState === 'loading') {
                run.loading = true;
                renderSilent();
                renderControls();
                try { await Depict.load(); depictState = 'ready'; } catch (e) { depictState = 'failed'; }
                run.loading = false;
                renderStructure();
                if (run.aborted || !run.running) return;
            }
            run.tally = createTally(depictState === 'ready' ? (s => Depict.canonical(s)) : null);
            run.t0 = clock();
            const chunk = () => {
                run.timer = null;
                if (run.aborted || !run.running) return;
                const done = run.runner.work(CHUNK_MS, smi => { run.smiles.push(smi); run.tally.add(smi); });
                run.elapsed = clock() - run.t0;
                if (done) { finishSilent(run); return; }
                renderSilent();
                run.timer = setTimeout(chunk, 0);
            };
            renderSilent();
            renderControls();
            run.timer = setTimeout(chunk, 0);
        }

        function abortSilent() {
            if (!silentRunning()) return;
            silent.aborted = true;
            if (silent.timer) { clearTimeout(silent.timer); silent.timer = null; }
            finishSilent(silent);
        }

        function finishSilent(run) {
            if (!run.running) return;
            run.running = false;
            if (run.t0) run.elapsed = clock() - run.t0;
            if (!run.tally) run.tally = createTally(null);
            renderSilent();
            renderGallery(run);
            renderControls();
        }

        function renderSilent() {
            const run = silent;
            if (!run) { ui.silentPanel.hidden = true; return; }
            ui.silentPanel.hidden = false;
            ui.silentFormula.textContent = run.formula;
            const st = run.runner.stats;
            const tally = run.tally;
            ui.progress.hidden = !run.running;
            if (run.running) {
                ui.progressText.textContent = run.loading ? t('xp.silentLoading') : t('xp.silentRunning', { k: Math.max(st.hDistributions, 1), total: run.total });
                ui.barFill.style.width = (run.total ? Math.min(100, 100 * Math.max(st.hDistributions - 1, 0) / run.total) : 0).toFixed(1) + '%';
            }
            ui.abort.hidden = !run.running;
            ui.download.hidden = run.running || !run.smiles.length;
            const gen = tally ? tally.total : 0;
            const dist = tally && tally.distinct !== null ? tally.distinct : null;
            ui.cGen.v.textContent = num(gen);
            ui.cDist.v.textContent = dist === null ? '–' : num(dist);
            ui.cHd.v.textContent = num(st.hDistributions);
            ui.cHd.sub.textContent = run.running ? '' : t('xp.hdistWith', { k: num(st.withStructures) });
            ui.cTime.v.textContent = !run.t0 ? '–' : run.elapsed < 1000
                ? t('xp.ms', { ms: num(Math.max(1, Math.round(run.elapsed))) })
                : t('xp.seconds', { s: num(run.elapsed / 1000, 1) });
            ui.silentMsg.hidden = run.running;
            ui.silentNote.hidden = run.running || dist === null || !gen;
            if (!run.running) {
                const p = { formula: run.formula, gen: num(gen), dist: dist === null ? '–' : num(dist), hd: num(st.hDistributions), total: num(run.total) };
                let key = 'xp.silentDone', type = 'ok';
                if (run.aborted) { key = 'xp.silentAborted'; type = 'warn'; } else if (!gen) { key = 'xp.silentNone'; type = 'warn'; }
                let text = t(key, p);
                if (tally && tally.distinct === null && gen) text += ' ' + t('xp.noCanon');
                if (tally && tally.unreadable) text += ' ' + t('xp.unreadable', { n: tally.unreadable });
                ui.silentMsg.className = 'status xp-silent-msg ' + type;
                ui.silentMsg.textContent = text;
            }
            const distinctCount = !run.running && dist !== null ? dist : 0;
            ui.galleryNote.hidden = distinctCount <= GALLERY_MAX;
            if (!ui.galleryNote.hidden) ui.galleryNote.textContent = t('xp.galleryCap', { k: num(GALLERY_MAX), n: num(distinctCount) });
        }

        function renderGallery(run) {
            ui.gallery.replaceChildren();
            if (!run.tally || run.tally.distinct === null) return;
            const shown = run.tally.entries().slice(0, GALLERY_MAX);
            let k = 0;
            const batch = () => {
                if (silent !== run) return;
                const t0 = clock();
                while (k < shown.length && clock() - t0 < CHUNK_MS) { ui.gallery.appendChild(card(shown[k], k)); k++; }
                if (k < shown.length) setTimeout(batch, 0);
            };
            batch();
        }

        function card(entry, k) {
            const pic = h('div', { class: 'pic' });
            let svg = null;
            if (depictState === 'ready' && entry.canonical) {
                try { svg = Depict.svgFromSmiles(entry.smiles, { width: 220, height: 170 }); } catch (e) { svg = null; }
            }
            if (svg) pic.innerHTML = svg;
            return h('div', { class: 'card xp-card' },
                h('span', { class: 'tag', text: '×' + entry.count, title: t('xp.timesTitle') }),
                pic,
                h('div', { class: 'meta', text: `${k + 1} · ${entry.smiles}` }));
        }

        function downloadSmiles(run) {
            if (!run || !run.smiles.length) return;
            const blob = new Blob([run.smiles.join('\n') + '\n'], { type: 'text/plain' });
            const url = URL.createObjectURL(blob);
            const a = h('a', { href: url, download: `weblucy-${run.formula}-${run.smiles.length}.smi` });
            doc.body.appendChild(a);
            a.click();
            doc.body.removeChild(a);
            setTimeout(() => URL.revokeObjectURL(url), 1000);
        }

        // ---------------------------------------------------------- start
        if (depictState === 'loading') {
            Depict.load().then(() => { depictState = 'ready'; renderStructure(); },
                () => { depictState = 'failed'; renderStructure(); });
        }
        if (hasI18N) {
            I18N.apply(section);
            I18N.onChange(() => { renderAll(); if (silent) renderSilent(); });
        }
        renderAll();

        const handle = {
            ui,
            createMatrix,
            get model() { return model; },
            get hs() { return hs.slice(); },
            get stepper() { return stepper; },
            get silent() { return silent; }
        };
        mounted.set(section, handle);
        return handle;
    }

    return { core, mount, TEXTS };
});
