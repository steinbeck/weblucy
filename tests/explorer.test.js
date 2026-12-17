// Tests for js/explorer.js (bond matrix explorer). Run with: node --test tests/
// Regression tests for the errors of the old WebLucy (app.js until 2026-12):
//   1. two heavy atoms: the step mode never found a structure,
//   2. the structure counter counted the same structure several times,
//   3. the silent generation sorted H counts across elements and lost structures,
//   4. the silent generation blocked the browser and started a download unasked,
//   5. the drawing came from a remote service (now RDKit.js, locally).
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const Explorer = require('../js/explorer.js');
const X = Explorer.core;
const initRDKit = require('../vendor/rdkit/RDKit_minimal.js');

let RD;
test.before(async () => { RD = await initRDKit(); });

function canonical(smiles) {
    const m = RD.get_mol(smiles);
    if (!m) return null;
    const c = m.get_smiles();
    m.delete();
    return c;
}

/** Silent generation with canonical counting, as the view does it. */
function silent(formula, order) {
    const m = X.buildAtoms(formula);
    const r = X.generateAll(m.atoms, m.totalH, order || 'asc');
    const tally = X.createTally(canonical);
    r.smiles.forEach(s => tally.add(s));
    return {
        generated: r.smiles.length, distinct: tally.distinct, hDistributions: r.hDistributions,
        set: new Set(tally.entries().map(e => e.smiles)), tally
    };
}

/** Step mode through to the end for one hydrogen distribution. */
function stepAll(formula, hs, order) {
    const m = X.buildAtoms(formula);
    const st = X.createStepper(m.atoms, hs, order || 'asc');
    const snaps = [];
    let s;
    while ((s = st.forward())) snaps.push(s);
    return { st, snaps, last: X.cellOrder(m.atoms.length).length - 1, m };
}

/** Every labelled hydrogen distribution (no symmetry reduction). */
function* allDistributions(atoms, totalH) {
    const hs = new Array(atoms.length).fill(0);
    function* rec(i, left) {
        if (i === atoms.length) { if (left === 0) yield hs.slice(); return; }
        for (let x = 0; x <= Math.min(atoms[i].maxH, left); x++) { hs[i] = x; yield* rec(i + 1, left - x); }
    }
    yield* rec(0, totalH);
}

/** Brute force: all labelled distributions, plain step search without pruning. */
function bruteForce(formula) {
    const m = X.buildAtoms(formula);
    const set = new Set();
    for (const hs of allDistributions(m.atoms, m.totalH)) {
        const s = X.createSearch(m.atoms, hs, 'asc', { prune: false });
        let ev;
        while ((ev = s.next())) if (ev.result === 'structure') set.add(canonical(s.smiles()));
    }
    return set;
}

const sorted = set => [...set].sort();

// ------------------------------------------------------------------ formula and matrix

test('formula: heavy atoms in formula order, H count, readable errors', () => {
    const m = X.buildAtoms('C4H10O');
    assert.deepEqual(m.atoms.map(a => a.sym), ['C', 'C', 'C', 'C', 'O']);
    assert.deepEqual(m.atoms.map(a => a.maxH), [3, 3, 3, 3, 1]);
    assert.equal(m.totalH, 10);
    assert.equal(m.bondOrders, 4);
    assert.deepEqual(X.labels(m.atoms), ['C1', 'C2', 'C3', 'C4', 'O5']);
    assert.deepEqual(X.buildAtoms('OC2H6').atoms.map(a => a.sym), ['O', 'C', 'C']);
    const key = f => { try { X.buildAtoms(f); return 'ok'; } catch (e) { return e.key; } };
    assert.equal(key(''), 'xp.err.empty');
    assert.equal(key('c4h10'), 'xp.err.formula');
    assert.equal(key('C4Xx'), 'xp.err.element');
    assert.equal(key('CH4'), 'xp.err.few');
    assert.equal(key('C2H8'), 'xp.err.manyH');
    assert.equal(X.buildAtoms('C2H5').parityOk, false);
});

test('cell order: lower triangle column by column', () => {
    assert.deepEqual(X.cellOrder(4), [[1, 0], [2, 0], [3, 0], [2, 1], [3, 1], [3, 2]]);
    assert.deepEqual(X.cellOrder(2), [[1, 0]]);
});

test('random hydrogen distribution respects the sum and maxH per atom', () => {
    const m = X.buildAtoms('C4H10O');
    for (let k = 0; k < 50; k++) {
        const hs = X.randomHDistribution(m.atoms, m.totalH);
        assert.equal(hs.reduce((s, x) => s + x, 0), 10);
        hs.forEach((x, i) => assert.ok(x >= 0 && x <= m.atoms[i].maxH));
    }
});

// ------------------------------------------------------------------ error 1: two heavy atoms

test('error 1: with two heavy atoms the step mode finds the structure', () => {
    const cases = [['C2H6', [3, 3], 'CC'], ['CH4O', [3, 1], 'CO'], ['C2H4', [2, 2], 'C=C'], ['HCN', [1, 0], 'C#N'], ['C2H2', [1, 1], 'C#C']];
    for (const [f, hs, smiles] of cases) {
        const r = stepAll(f, hs);
        const hits = r.snaps.filter(s => s.result === 'structure');
        assert.equal(hits.length, 1, f);
        assert.equal(r.st.found, 1, f);
        assert.equal(canonical(r.st.structures[0].smiles), smiles, f);
        assert.ok(r.st.exhausted, f);
    }
    // C2H6: the very first step sets the only cell and is already the structure
    const first = stepAll('C2H6', [3, 3]).snaps[0];
    assert.equal(first.cell, 0);
    assert.equal(first.result, 'structure');
});

// ------------------------------------------------------------------ error 2: counter

test('error 2: C4H10 with H 3,2,2,3 gives 2 structures, judged only at the last cell', () => {
    const r = stepAll('C4H10', [3, 2, 2, 3]);
    assert.equal(r.st.found, 2);
    const hits = r.snaps.filter(s => s.result === 'structure');
    assert.equal(hits.length, 2);
    hits.forEach(s => assert.equal(s.cell, r.last));
    // states with all valences satisfied before the last cell exist (there the old code counted again)
    const free = [1, 2, 2, 1];
    const early = r.snaps.filter(s => {
        if (s.cell === r.last) return false;
        const sum = [0, 0, 0, 0];
        r.st.cells.forEach(([i, j], q) => { if (s.vals[q] > 0) { sum[i] += s.vals[q]; sum[j] += s.vals[q]; } });
        return sum.every((x, k) => x === free[k]);
    });
    assert.ok(early.length > 0);
    assert.ok(early.every(s => s.result === null));
    assert.deepEqual(sorted(new Set(r.st.structures.map(s => canonical(s.smiles)))), ['CCCC']);
});

test('error 2: stepping back and forward again does not count twice', () => {
    const m = X.buildAtoms('C4H10');
    const st = X.createStepper(m.atoms, [3, 2, 2, 3], 'asc');
    let s;
    while ((s = st.forward()) && s.result !== 'structure');
    assert.equal(st.found, 1);
    const atHit = st.current;
    for (let k = 0; k < 6; k++) assert.ok(st.back());
    assert.equal(st.current.count, 0);
    assert.equal(st.atEnd, false);
    for (let k = 0; k < 6; k++) st.forward();
    assert.equal(st.current, atHit);
    assert.equal(st.found, 1);
    assert.equal(st.structures.length, 1);
    while (st.forward());
    assert.equal(st.found, 2);
    assert.equal(st.structures.length, 2);
    // all the way back to the empty matrix and forward to the end again: still 2
    while (st.back());
    assert.equal(st.current.kind, 'start');
    while (st.forward());
    assert.equal(st.found, 2);
});

test('step mode counts exactly the valid fillings; order 3-2-1 finds the same ones', () => {
    for (const [f, hs] of [['C4H10O', [3, 2, 2, 2, 1]], ['C4H8', [2, 2, 2, 2]], ['C3H4', [1, 1, 2]], ['CH4N2O', [0, 2, 2, 0]]]) {
        const asc = stepAll(f, hs, 'asc');
        const desc = stepAll(f, hs, 'desc');
        const m = X.buildAtoms(f);
        const pruned = X.createSearch(m.atoms, hs, 'asc', { prune: true });
        let n = 0;
        while (pruned.run(1e9) === 'structure') n++;
        assert.equal(asc.st.found, n, f);
        assert.equal(desc.st.found, n, f);
        const key = r => sorted(r.st.structures.map(s => canonical(s.smiles)));
        assert.deepEqual(key(desc), key(asc), f);
    }
});

// ------------------------------------------------------------------ error 3: hydrogen distributions

test('error 3: H distributions are sorted only within an element', () => {
    const m = X.buildAtoms('C4H10O');
    const d = [...X.hDistributions(m.atoms, m.totalH)].map(x => x.join(','));
    assert.ok(d.includes('3,3,3,0,1'), 'tert-butanol: three CH3, one C without H, OH');
    assert.equal(d.length, 5);
    const o = X.buildAtoms('OC2H6');
    assert.deepEqual([...X.hDistributions(o.atoms, o.totalH)].map(x => x.join(',')), ['1,3,2', '0,3,3']);
    // exactly one representative per class of labelled distributions (within-element permutations)
    for (const f of ['C4H10O', 'CH4N2O', 'CH2O3', 'C3H7NO', 'C2H3ClO', 'C4H8']) {
        const a = X.buildAtoms(f);
        const canon = hs => a.atoms.map((x, k) => x.sym + ':' + hs[k]).reduce((acc, s, k) => {
            const sym = a.atoms[k].sym;
            (acc[sym] = acc[sym] || []).push(hs[k]);
            return acc;
        }, {});
        const keyOf = hs => JSON.stringify(Object.entries(canon(hs)).map(([s, l]) => [s, l.sort((p, q) => q - p)]));
        const want = new Set([...allDistributions(a.atoms, a.totalH)].map(keyOf));
        const got = [...X.hDistributions(a.atoms, a.totalH)].map(keyOf);
        assert.equal(got.length, new Set(got).size, f + ': no duplicates');
        assert.deepEqual(new Set(got), want, f);
        assert.equal(X.countHDistributions(a.atoms, a.totalH), want.size, f);
    }
});

test('error 3: C4H10O gives 19 structures, 7 distinct (tert-butanol included)', () => {
    const r = silent('C4H10O');
    assert.equal(r.generated, 19);
    assert.equal(r.distinct, 7);
    assert.equal(r.hDistributions, 5);
    assert.deepEqual(sorted(r.set), ['CC(C)(C)O', 'CC(C)CO', 'CCC(C)O', 'CCCCO', 'CCCOC', 'CCOCC', 'COC(C)C']);
    assert.equal(r.tally.entries().find(e => e.smiles === 'CCCCO').count, 6);
});

test('error 3: urea, carbonic acid and OC2H6 are found', () => {
    assert.ok(silent('CH4N2O').set.has('NC(N)=O'));
    assert.ok(silent('CH2O3').set.has('O=C(O)O'));
    assert.deepEqual(sorted(silent('OC2H6').set), ['CCO', 'COC']);
    assert.deepEqual(sorted(silent('C2H6O').set), ['CCO', 'COC']);
});

test('constitutions: C5H12 = 3, C4H8 = 5, C6H6 = 217', () => {
    const c5 = silent('C5H12');
    assert.equal(c5.distinct, 3);
    assert.equal(c5.generated, 10);
    const c4 = silent('C4H8');
    assert.equal(c4.distinct, 5);
    assert.deepEqual(sorted(c4.set), ['C1CCC1', 'C=C(C)C', 'C=CCC', 'CC1CC1', 'CC=CC']);
    const c6 = silent('C6H6');
    assert.equal(c6.distinct, 217);
    assert.equal(c6.generated, 2581);
    assert.ok(c6.set.has('c1ccccc1'));
});

test('silent generation is complete: same constitutions as brute force over all labelled distributions', () => {
    for (const f of ['C4H10O', 'C4H8', 'CH4N2O', 'CH2O3', 'C3H4', 'C3H6O', 'C2H3N']) {
        assert.deepEqual(sorted(silent(f).set), sorted(bruteForce(f)), f);
    }
});

// ------------------------------------------------------------------ error 4: slices, no download

test('error 4: silent generation runs in slices and gives the same result as in one go', () => {
    const m = X.buildAtoms('C6H6');
    const run = X.createSilentRun(m.atoms, m.totalH, 'asc');
    const smiles = [];
    let slices = 0;
    while (!run.work(0, s => smiles.push(s))) slices++;
    assert.ok(slices > 1);
    assert.equal(run.work(0), true);
    assert.equal(smiles.length, 2581);
    assert.equal(run.stats.structures, 2581);
    assert.equal(run.stats.hDistributions, 7);
    assert.deepEqual(smiles, X.generateAll(m.atoms, m.totalH, 'asc').smiles);
});

test('tally: counts duplicates by canonical SMILES; without RDKit nothing is claimed', () => {
    const t = X.createTally(canonical);
    ['CCO', 'OCC', 'C(O)C', 'COC'].forEach(s => t.add(s));
    assert.equal(t.total, 4);
    assert.equal(t.distinct, 2);
    assert.deepEqual(t.entries().map(e => [e.smiles, e.count]), [['CCO', 3], ['COC', 1]]);
    const none = X.createTally(null);
    none.add('CCO');
    assert.equal(none.total, 1);
    assert.equal(none.distinct, null);
});

// ------------------------------------------------------------------ error 5: local drawing

test('error 5: no remote service, no Kekule.js, no JSZip', () => {
    const src = fs.readFileSync(path.join(__dirname, '..', 'js', 'explorer.js'), 'utf8');
    for (const word of ['naturalproducts', 'Kekule', 'JSZip', 'fetch(', 'http://', 'https://']) {
        assert.ok(!src.includes(word), word);
    }
});

// ------------------------------------------------------------------ the view, on a small DOM stub

function makeDom() {
    class N {
        constructor(doc) { this.ownerDocument = doc; this.childNodes = []; this.parentNode = null; }
        appendChild(c) { if (c.parentNode) c.parentNode.removeChild(c); c.parentNode = this; this.childNodes.push(c); return c; }
        removeChild(c) { const i = this.childNodes.indexOf(c); if (i >= 0) this.childNodes.splice(i, 1); c.parentNode = null; return c; }
        replaceChildren(...cs) { this._html = null; this.childNodes.forEach(c => { c.parentNode = null; }); this.childNodes = []; cs.forEach(c => this.appendChild(c)); }
        remove() { if (this.parentNode) this.parentNode.removeChild(this); }
        get textContent() { return this.childNodes.map(c => c.textContent).join(''); }
        set textContent(v) { this.replaceChildren(); if (v !== '' && v !== null && v !== undefined) this.appendChild(new T(this.ownerDocument, String(v))); }
    }
    class T extends N {
        constructor(doc, data) { super(doc); this.data = data; }
        get textContent() { return this.data; }
        set textContent(v) { this.data = String(v); }
    }
    class E extends N {
        constructor(doc, tag) {
            super(doc);
            this.tagName = tag.toUpperCase();
            this.attributes = {}; this.listeners = {}; this.style = {};
            this.className = ''; this.hidden = false; this.disabled = false; this.value = ''; this.title = '';
            this._html = null;
        }
        setAttribute(k, v) { this.attributes[k] = String(v); }
        getAttribute(k) { return k in this.attributes ? this.attributes[k] : null; }
        get classList() {
            const el = this;
            const list = () => el.className.split(/\s+/).filter(Boolean);
            const api = {
                contains: c => list().includes(c),
                add: c => { if (!api.contains(c)) el.className = [...list(), c].join(' '); },
                remove: c => { el.className = list().filter(x => x !== c).join(' '); },
                toggle: (c, force) => { const want = force === undefined ? !api.contains(c) : !!force; if (want) api.add(c); else api.remove(c); return want; }
            };
            return api;
        }
        set innerHTML(v) { this.replaceChildren(); this._html = String(v); }
        get innerHTML() { return this._html || ''; }
        get children() { return this.childNodes.filter(c => c instanceof E); }
        addEventListener(type, f) { (this.listeners[type] = this.listeners[type] || []).push(f); }
        dispatchEvent(ev) { ev.target = this; (this.listeners[ev.type] || []).forEach(f => f(ev)); return !ev.defaultPrevented; }
        click() {
            if (this.disabled) return;
            this.dispatchEvent(event('click'));
            if (this.tagName === 'A') this.ownerDocument.clickedLinks.push({ href: this.href, download: this.download });
        }
    }
    const event = type => ({ type, defaultPrevented: false, preventDefault() { this.defaultPrevented = true; } });
    const doc = { clickedLinks: [] };
    doc.createElement = tag => new E(doc, tag);
    doc.createTextNode = s => new T(doc, s);
    doc.body = doc.createElement('body');
    return { doc, event };
}

function setupView() {
    const { doc, event } = makeDom();
    const dict = {};
    const calls = { structureSvg: [], objectUrls: [] };
    global.I18N = {
        add(table) { for (const k of Object.keys(table)) dict[k] = table[k][0]; },
        t(k, p) { let s = dict[k] !== undefined ? dict[k] : k; if (p) s = s.replace(/\{(\w+)\}/g, (m, q) => (p[q] !== undefined ? p[q] : m)); return s; },
        apply() {}, onChange() {}, num: x => String(x), lang: 'de'
    };
    global.Depict = {
        load: () => Promise.resolve(), isReady: () => true, canonical,
        svgFromSmiles: s => `<svg data-smiles="${s}"></svg>`,
        structureSvg: (atoms, bonds, opts) => { calls.structureSvg.push({ atoms, bonds, opts }); return '<svg></svg>'; }
    };
    const origUrl = URL.createObjectURL;
    URL.createObjectURL = blob => { calls.objectUrls.push(blob); return 'blob:test'; };
    const section = doc.createElement('section');
    const v = Explorer.mount(section);
    const cleanup = () => { URL.createObjectURL = origUrl; delete global.I18N; delete global.Depict; };
    const create = formula => { v.ui.formula.value = formula; v.ui.form.dispatchEvent(event('submit')); };
    return { v, doc, event, calls, cleanup, create, section };
}

const tick = (ms) => new Promise(r => setTimeout(r, ms || 0));

test('view: two heavy atoms, counter, back and forward, local drawing with atom numbers', async () => {
    const s = setupView();
    try {
        const { v } = s;
        assert.equal(v.ui.forward.disabled, true);
        s.create('C2H6');
        assert.equal(v.model.atoms.length, 2);
        assert.deepEqual(v.hs, [3, 3]);
        v.ui.forward.click();
        assert.equal(v.ui.structCount.textContent, '1 gefunden');
        assert.match(v.ui.leaf.textContent, /Struktur Nr\. 1 gefunden/);
        assert.equal(s.calls.structureSvg.length, 1);
        assert.equal(s.calls.structureSvg[0].opts.numbers, true);
        assert.equal(v.ui.pic.innerHTML, '<svg></svg>');

        // C4H10 with the H distribution 3,2,2,3 typed into the table
        s.create('C4H10');
        const inputs = v.ui.atoms.children[0].children[1].children.map(tr => tr.children[2].children[0]);
        [3, 2, 2, 3].forEach((x, k) => { inputs[k].value = String(x); inputs[k].dispatchEvent(s.event('change')); });
        assert.deepEqual(v.hs, [3, 2, 2, 3]);
        let guard = 0;
        while (!v.ui.forward.disabled && guard++ < 10000) v.ui.forward.click();
        assert.equal(v.ui.structCount.textContent, '2 gefunden');
        assert.match(v.ui.status.textContent, /2 Strukturen/);
        for (let k = 0; k < 5; k++) v.ui.back.click();
        assert.match(v.ui.replay.textContent, /Verlauf/);
        for (let k = 0; k < 5; k++) v.ui.forward.click();
        assert.equal(v.ui.structCount.textContent, '2 gefunden');
        assert.equal(v.stepper.structures.length, 2);
        assert.equal(v.ui.forward.disabled, true);
        assert.equal(v.ui.reset.disabled, false);
        v.ui.reset.click();
        assert.equal(v.ui.structCount.textContent, '0 gefunden');

        // a wrong H sum is reported at the start, not before
        inputs[0].value = '2';
        inputs[0].dispatchEvent(s.event('change'));
        assert.equal(v.ui.status.className.includes('warn'), true);
        v.ui.forward.click();
        assert.equal(v.ui.status.className.includes('error'), true);
        assert.equal(v.stepper, null);
    } finally { s.cleanup(); }
});

test('view: automatic stepping stops by itself at the end', async () => {
    const s = setupView();
    try {
        const { v } = s;
        s.create('C2H6'); // the only H distribution is 3,3
        v.ui.speed.value = '50';
        v.ui.auto.click();
        assert.equal(v.ui.auto.textContent, 'Stopp');
        for (let k = 0; k < 60 && v.ui.auto.textContent === 'Stopp'; k++) await tick(20);
        assert.equal(v.ui.auto.textContent, 'Automatisch');
        assert.equal(v.ui.structCount.textContent, '1 gefunden');
        assert.match(v.ui.status.textContent, /durchlaufen/);
    } finally { s.cleanup(); }
});

test('error 4 (view): silent generation shows the numbers on the page and downloads only on request', async () => {
    const s = setupView();
    try {
        const { v } = s;
        s.create('C4H10O');
        v.ui.silent.click();
        assert.equal(v.ui.silentPanel.hidden, false);
        for (let k = 0; k < 200 && v.silent.running; k++) await tick(5);
        assert.equal(v.silent.running, false);
        assert.equal(v.ui.cGen.v.textContent, '19');
        assert.equal(v.ui.cDist.v.textContent, '7');
        assert.equal(v.ui.cHd.v.textContent, '5');
        assert.match(v.ui.silentMsg.textContent, /19 Strukturen erzeugt, davon 7 verschieden, aus 5 Wasserstoffverteilungen/);
        await tick(20);
        assert.equal(v.ui.gallery.children.length, 7);
        const tags = v.ui.gallery.children.map(c => c.children[0].textContent).sort();
        assert.deepEqual(tags, ['×1', '×1', '×2', '×2', '×3', '×4', '×6']);
        // nothing downloaded so far
        assert.equal(s.calls.objectUrls.length, 0);
        assert.equal(s.doc.clickedLinks.length, 0);
        assert.equal(v.ui.download.hidden, false);
        v.ui.download.click();
        assert.equal(s.calls.objectUrls.length, 1);
        assert.equal(s.doc.clickedLinks.length, 1);
        assert.match(s.doc.clickedLinks[0].download, /C4H10O-19\.smi$/);
        const text = await s.calls.objectUrls[0].text();
        assert.equal(text.trim().split('\n').length, 19);
    } finally { s.cleanup(); }
});

test('error 4 (view): silent generation can be aborted', async () => {
    const s = setupView();
    try {
        const { v } = s;
        s.create('C6H6');
        v.ui.silent.click();
        assert.equal(v.silent.running, true);
        assert.equal(v.ui.abort.hidden, false);
        assert.equal(v.ui.forward.disabled, true);
        v.ui.abort.click();
        assert.equal(v.silent.running, false);
        assert.equal(v.silent.aborted, true);
        assert.match(v.ui.silentMsg.textContent, /abgebrochen/);
        await tick(50);
        assert.equal(v.silent.tally.total, 0);
        assert.equal(s.calls.objectUrls.length, 0);
        assert.equal(v.ui.forward.disabled, false);
    } finally { s.cleanup(); }
});

// ------------------------------------------------------------------ the view in the full page (jsdom, optional)
// Skipped when jsdom is not installed (see tests/ui.test.js: install it outside the repo, set NODE_PATH).

let JSDOM = null;
try { ({ JSDOM } = require('jsdom')); } catch (e) { /* optional */ }

test('page: bond matrix view with real DOM, RDKit drawing and language switch', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const REPO = path.join(__dirname, '..');
    const html = fs.readFileSync(path.join(REPO, 'index.html'), 'utf8').replace(/<script[^>]*><\/script>/g, '');
    const dom = new JSDOM(html, { url: 'https://example.org/weblucy/?lang=de#matrix', runScripts: 'outside-only', pretendToBeVisual: true });
    const w = dom.window;
    w.initRDKitModule = () => Promise.resolve(RD);
    const errors = [];
    w.addEventListener('error', e => errors.push(e.message));
    for (const f of ['js/i18n.js', 'js/lucy-core.js', 'js/depict.js', 'js/explorer.js', 'js/lucy-ui.js', 'js/app.js']) {
        w.eval(fs.readFileSync(path.join(REPO, f), 'utf8'));
    }
    w.document.dispatchEvent(new w.Event('DOMContentLoaded'));
    await tick(50);
    const $ = s => w.document.querySelector(s);
    const $$ = s => [...w.document.querySelectorAll(s)];
    const button = key => $$('#view-matrix button').find(b => b.dataset.i18n === key);
    try {
        assert.equal($('#view-matrix').hidden, false);
        assert.equal($('#xp-speed').value, '100');
        $('#xp-formula').value = 'C2H6';
        $('.xp-form button[type=submit]').click();
        button('xp.forward').click();
        assert.equal($('.xp-count').textContent, '1 gefunden');
        assert.ok($('.xp-pic svg'), 'structure drawn');
        assert.equal($$('.xp-pic svg .note').length, 2, 'atom numbers drawn as notes');
        assert.equal($$('table.xm td.cur').length, 2);
        assert.equal($$('table.xm td.b1').length, 2);

        $('#xp-formula').value = 'C4H10O';
        $('.xp-form button[type=submit]').click();
        button('xp.silent').click();
        for (let k = 0; k < 300 && $('.xp-silent-msg').hidden; k++) await tick(5);
        assert.match($('.xp-silent-msg').textContent, /19 Strukturen erzeugt, davon 7 verschieden, aus 5 Wasserstoffverteilungen/);
        await tick(50);
        assert.equal($$('.xp-gallery .card svg').length, 7);

        $('#lang-toggle').click();
        assert.equal(button('xp.forward').textContent, 'Forward →');
        assert.match($('.xp-silent-msg').textContent, /19 structures generated, 7 of them distinct/);
        assert.deepEqual(errors, []);
    } finally {
        w.close();
    }
});
