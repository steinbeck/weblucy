// Tests for js/lucy-core.js. Run with: node --test tests/
// Expected solution counts were computed with LSD 3.4.10 (Nuzillard) on the same files.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const L = require('../js/lucy-core.js');
const initRDKit = require('../vendor/rdkit/RDKit_minimal.js');

const EX = path.join(__dirname, '..', 'examples');
const read = (f) => fs.readFileSync(path.join(EX, f), 'utf8');

let RD;
test.before(async () => { RD = await initRDKit(); });

function canonical(smiles) {
    const m = RD.get_mol(smiles);
    assert.ok(m, `RDKit cannot read ${smiles}`);
    const c = m.get_smiles();
    m.delete();
    return c;
}

function run(text, options, problemOptions) {
    const ds = typeof text === 'string' ? L.parseLSD(text) : text;
    const P = L.buildProblem(ds, problemOptions);
    const r = L.solveAll(P, options);
    const distinct = [...new Set(r.solutions.map(s => canonical(s.smiles)))].sort();
    return { ...r, distinct, ds, P };
}

const without = (text, re) => text.split('\n').filter(l => !re.test(l)).join('\n');

test('LSD reader understands the commands of the examples', () => {
    const ds = L.parseLSD(read('essigester.lsd'));
    assert.equal(ds.atoms.length, 6);
    assert.equal(ds.hsqc.length, 3);
    assert.equal(ds.hmbc.length, 4);
    assert.equal(ds.cosy.length, 1);
    assert.equal(ds.props.length, 1);
    assert.deepEqual(ds.warnings, []);
    assert.equal(ds.atoms[0].comment, '171.1 ppm, C=O');
    assert.equal(ds.shix[1], 171.1);
});

test('LSD reader: grouped atoms, ranges, unknown commands', () => {
    const ds = L.parseLSD('MULT 1 C 3 3\nMULT 2 C 3 0\nMULT 3 C 3 2\nHMBC (1 2) 3 2 4\nFOOO 1\nDEFF F1 "x"\n');
    assert.deepEqual(ds.hmbc[0].c, [1, 2]);
    assert.equal(ds.hmbc[0].min, 2);
    assert.equal(ds.hmbc[0].max, 4);
    assert.equal(ds.warnings.length, 2);
});

test('LSD writer output reads back to the same data', () => {
    for (const f of fs.readdirSync(EX).filter(x => x.endsWith('.lsd'))) {
        const a = L.parseLSD(read(f));
        const b = L.parseLSD(L.writeLSD(a));
        for (const key of ['atoms', 'hsqc', 'bonds', 'shix', 'shih', 'lists', 'props', 'elim']) {
            assert.deepEqual(b[key], a[key], `${f}: ${key}`);
        }
        assert.deepEqual(b.hmbc.map(({ line, ...x }) => x), a.hmbc.map(({ line, ...x }) => x), `${f}: hmbc`);
        assert.deepEqual(b.cosy.map(({ line, ...x }) => x), a.cosy.map(({ line, ...x }) => x), `${f}: cosy`);
    }
});

test('formula and double bond equivalents', () => {
    const P = L.buildProblem(L.parseLSD(read('alpha-pinen.lsd')));
    assert.equal(P.formula, 'C10H16');
    assert.equal(L.dbe(P.atoms), 3);
    assert.equal(L.buildProblem(L.parseLSD(read('essigester.lsd'))).formula, 'C4H8O2');
});

test('alpha-pinene, 17 HMBC: the two LSD solutions', () => {
    const r = run(read('alpha-pinen.lsd'));
    assert.deepEqual(r.distinct, ['CC1=CC2CCC1C2(C)C', 'CC1=CCC2CC1C2(C)C']);
});

test('alpha-pinene, 11 HMBC: 20 constitutions as LSD', () => {
    const r = run(read('alpha-pinen-wenige-hmbc.lsd'));
    assert.equal(r.distinct.length, 20);
    assert.ok(r.distinct.includes('CC1=CCC2CC1C2(C)C'));
});

test('alpha-pinene without Bredt rule gives 12 more (bridgehead double bonds)', () => {
    const r = run(read('alpha-pinen-wenige-hmbc.lsd'), {}, { bredt: false });
    assert.equal(r.distinct.length, 32);
});

test('butan-2-ol: 2 candidates from MULT/HSQC, HMBC does not decide, COSY does', () => {
    const full = read('butan-2-ol.lsd');
    const noCosy = without(full, /^COSY/);
    const bare = without(noCosy, /^HMBC/);
    assert.deepEqual(run(bare).distinct, ['CC(C)CO', 'CCC(C)O']);
    assert.deepEqual(run(noCosy).distinct, ['CC(C)CO', 'CCC(C)O']);
    assert.deepEqual(run(full).distinct, ['CCC(C)O']);
});

test('ethyl acetate: PROP decides; 3 candidates without correlations', () => {
    const full = read('essigester.lsd');
    assert.deepEqual(run(full).distinct, ['CCOC(C)=O']);
    const noProp = without(full, /^(PROP|ELEM)/);
    assert.deepEqual(run(noProp).distinct, ['CCC(=O)OC', 'CCOC(C)=O']);
    const bare = without(noProp, /^(HMBC|COSY)/);
    assert.deepEqual(run(bare).distinct, ['CCC(=O)OC', 'CCOC(C)=O', 'COCC(C)=O']);
});

test('4J trap: a 4J correlation entered as 2J/3J leaves no solution, ELIM 1 4 repairs it', () => {
    const trap = read('essigester-4j-falle.lsd');
    assert.equal(run(trap).solutions.length, 0);
    assert.deepEqual(run(trap + '\nELIM 1 4\n').distinct, ['CCOC(C)=O']);
});

test('regression LUCY 1995: Morgan numbers without element merged two ethers', () => {
    const r = run(read('c4h10o-ether.lsd'));
    assert.deepEqual(r.distinct, ['CCCOC', 'CCOCC']);
});

test('regression LUCY 1995: HMBC between the two highest-numbered carbons', () => {
    // MOL.C ran past the end of its matrix in find_next_coloc_signal() for this signal
    const r = run('MULT 1 C 3 3\nMULT 2 C 3 2\nMULT 3 C 3 2\nMULT 4 C 3 3\nHSQC 3 3\nHMBC 4 3\n');
    assert.deepEqual(r.distinct, ['CCCC']);
});

test('pinene data of 1995 (PINEN.LUC, 14 COLOC pairs) give the 2 hits of LUCY', () => {
    // COLOC pairs of PINEN.LUC are carbon-carbon "proximities"; as HMBC c h with h on the second carbon
    const pairs = [[1, 6], [1, 9], [2, 9], [3, 9], [3, 8], [3, 10], [4, 3], [4, 8], [4, 10], [5, 6], [5, 8], [5, 10], [6, 7], [8, 10]];
    const H = [0, 0, 1, 1, 1, 0, 2, 2, 3, 3, 3];
    let text = '';
    for (let i = 1; i <= 10; i++) text += `MULT ${i} C ${i <= 2 ? 2 : 3} ${H[i]}\n`;
    for (let i = 1; i <= 10; i++) if (H[i]) text += `HSQC ${i} ${i}\n`;
    // a proximity C_a - C_b holds whichever carbon carries the hydrogen
    for (const [a, b] of pairs) {
        if (H[b]) text += `HMBC ${a} ${b}\n`;
        else text += `HMBC ${b} ${a}\n`;
    }
    const r = run(text);
    assert.equal(r.distinct.length, 2);
    assert.ok(r.distinct.includes('CC1=CCC2CC1C2(C)C'));
});

test('options: minimum ring size and no heteroatom-heteroatom bonds', () => {
    const c4h8 = 'MULT 1 C 3 2\nMULT 2 C 3 2\nMULT 3 C 3 2\nMULT 4 C 3 2\n';
    assert.deepEqual(run(c4h8).distinct, ['C1CCC1']);
    assert.equal(run(c4h8, {}, { minRing: 5 }).solutions.length, 0);
    const peroxide = 'MULT 1 C 3 3\nMULT 2 C 3 3\nMULT 3 O 3 0\nMULT 4 O 3 0\n';
    // the artemisinin lesson of session 9: forbidding O-O removes the only answer
    assert.deepEqual(run(peroxide).distinct, ['COOC']);
    assert.equal(run(peroxide, {}, { noHeteroHetero: true }).solutions.length, 0);
});

test('multiple bonds: sp atoms get a triple bond or two double bonds', () => {
    const r = run('MULT 1 C 1 0\nMULT 2 C 1 0\nMULT 3 C 3 3\nMULT 4 C 3 3\n');
    assert.deepEqual(r.distinct, ['CC#CC']);
    const allene = run('MULT 1 C 2 2\nMULT 2 C 1 0\nMULT 3 C 2 2\n');
    assert.deepEqual(allene.distinct, ['C=C=C']);
});

test('benzene Kekule structures collapse to one constitution', () => {
    let text = '';
    for (let i = 1; i <= 6; i++) text += `MULT ${i} C 2 1\n`;
    const r = run(text, {}, { minRing: 6 });
    assert.deepEqual(r.distinct, ['c1ccccc1']);
});

test('SMILES writer produces valid SMILES with ring closures and charges', () => {
    const atoms = [{ sym: 'C', h: 3 }, { sym: 'N', h: 0, charge: 1 }, { sym: 'O', h: 0, charge: -1 }, { sym: 'O', h: 0 }];
    const s = L.toSmiles(atoms, [[0, 1, 1], [1, 2, 1], [1, 3, 2]]);
    assert.equal(canonical(s), canonical('C[N+]([O-])=O'));
    const ring = L.toSmiles([{ sym: 'C', h: 2 }, { sym: 'C', h: 2 }, { sym: 'C', h: 2 }], [[0, 1, 1], [1, 2, 1], [0, 2, 1]]);
    assert.equal(canonical(ring), 'C1CC1');
});

test('step mode yields interpretation and cell events and ends with done', () => {
    const P = L.buildProblem(L.parseLSD(read('butan-2-ol.lsd')));
    const r = L.createRun(P, { trace: true });
    const types = new Set();
    let last;
    for (const ev of r.iterator) { types.add(ev.type); last = ev; }
    for (const t of ['start', 'interpret', 'leaf', 'cell', 'solution', 'done']) assert.ok(types.has(t), t);
    assert.equal(last.type, 'done');
    assert.equal(r.state.finished, true);
});

test('dataset from a molecular formula', () => {
    const { dataset, totalH } = L.datasetFromFormula('C2H6O');
    assert.equal(totalH, 6);
    assert.deepEqual(dataset.atoms.map(a => a.el), ['C', 'C', 'O']);
    assert.throws(() => L.datasetFromFormula('C2H6Q'), /unknown element/);
    assert.throws(() => L.parseFormula('C2H6-'));
});

test('readable errors for inconsistent data', () => {
    assert.throws(() => L.buildProblem(L.parseLSD('MULT 1 C 3 5\nMULT 2 C 3 3\n')), /exceed valence/);
    assert.throws(() => L.buildProblem(L.parseLSD('MULT 1 C 2 2\nMULT 2 C 3 3\n')), /sp2/);
    assert.throws(() => L.buildProblem(L.parseLSD('MULT 1 C 3 3\nMULT 2 C 3 3\nHMBC 1 7\n')), /hydrogen 7/);
});

// Datasets of the 1995 thesis (chapter LUCTEST and applications), translated from LUCY's .COL files.
// Expected numbers of distinct constitutions computed with LSD 3.5.3 on the same files.
const THESIS = {
    'lucy1995-alpha-pinen.lsd': 2,
    'lucy1995-eupatoriochromen.lsd': 2,
    'lucy1995-precocen-ii.lsd': 1,
    'lucy1995-naphthofuran.lsd': 1,
    'lucy1995-tropanalkaloid.lsd': 3,
    'lucy1995-sendarwin.lsd': 14,
    'lucy1995-acanthifolin.lsd': 8,
    'lucy1995-maravuviasaeure.lsd': 4,
    'lucy1995-eurabidiol.lsd': 1
};
for (const [file, expected] of Object.entries(THESIS)) {
    test(`thesis dataset ${file}: ${expected} constitution(s) as LSD`, () => {
        const ds = L.parseLSD(read(file));
        assert.deepEqual(ds.warnings, [], 'all commands understood');
        assert.equal(run(ds).distinct.length, expected);
    });
}

test('LSD ring filters (DEFF ring3/ring4 + FEXP) set the minimum ring size and are written back', () => {
    const ds = L.parseLSD(read('lucy1995-sendarwin.lsd'));
    assert.equal(ds.minRing, 5);
    const again = L.parseLSD(L.writeLSD(ds));
    assert.equal(again.minRing, 5);
    assert.deepEqual(again.warnings, []);
});

test('one double-bond arrangement per skeleton, as LSD and LUCY (sendarwin without ring limit: 188)', () => {
    const text = fs.readFileSync(path.join(__dirname, 'data', 'sendarwin-ohne-ringgrenze.lsd'), 'utf8');
    assert.equal(run(text).distinct.length, 188);
    // all arrangements: the cyclobutadiene rings add their second Kekule structure
    assert.equal(run(text, { allPiVariants: true }).distinct.length, 276);
});

test('dynamic signal order (most constrained first) finds the same solutions as file order', () => {
    // polycarpol needs minutes in file order; it is checked with dynamic order below
    const files = fs.readdirSync(EX).filter(f => f.endsWith('.lsd') && f !== 'lucy1995-polycarpol.lsd');
    for (const f of files) {
        const a = run(read(f));
        const b = run(read(f), { order: 'dynamic' });
        assert.deepEqual(b.distinct, a.distinct, f);
    }
    const text = fs.readFileSync(path.join(__dirname, 'data', 'sendarwin-ohne-ringgrenze.lsd'), 'utf8');
    assert.equal(run(text, { order: 'dynamic' }).distinct.length, 188);
});

test('polycarpol (C30H48O2, 42 HMBC): 6 constitutions as LSD, fast with dynamic order', () => {
    const text = read('lucy1995-polycarpol.lsd');
    const t0 = Date.now();
    const r = run(text, { order: 'dynamic' });
    assert.equal(r.distinct.length, 6);
    assert.ok(Date.now() - t0 < 10000, 'took ' + (Date.now() - t0) + ' ms');
});

test('regression LUCY 1995: sp2 atoms must be able to pair into double bonds', () => {
    // MOL.C (Nov. 1995) treated every bond, HMBC-derived or not, as a plain "1" and lowered the
    // valence of sp2 atoms; it never checked that the sp2 atoms can be paired. For two sp2 CH2 and
    // two CH2 it reported the chain 1-4-3-2 with the sp2 atoms at both ends (a biradical).
    const r = run('MULT 1 C 2 2\nMULT 2 C 2 2\nMULT 3 C 3 2\nMULT 4 C 3 2\n');
    assert.equal(r.solutions.length, 0);
});

test('precheck of saturated atoms: same solutions, fewer interpretations tried', () => {
    const slow = ['lucy1995-acanthifolin.lsd', 'lucy1995-eurabidiol.lsd', 'lucy1995-precocen-ii.lsd', 'lucy1995-naphthofuran.lsd', 'lucy1995-polycarpol.lsd'];
    for (const f of fs.readdirSync(EX).filter(x => x.endsWith('.lsd') && !slow.includes(x))) {
        const on = run(read(f));
        const off = run(read(f), { precheckSaturated: false });
        assert.deepEqual(on.distinct, off.distinct, f);
        assert.ok(on.counters.interpretations <= off.counters.interpretations, f);
    }
    const on = run(read('alpha-pinen-wenige-hmbc.lsd'));
    const off = run(read('alpha-pinen-wenige-hmbc.lsd'), { precheckSaturated: false });
    assert.ok(on.counters.interpretations < off.counters.interpretations / 2,
        `${on.counters.interpretations} vs ${off.counters.interpretations}`);
});

test('precheck: HMBC 3 9 in pinene is cut at once when atoms 3 and 9 are both saturated', () => {
    const P = L.buildProblem(L.parseLSD(read('alpha-pinen-wenige-hmbc.lsd')));
    const r = L.createRun(P, { trace: true });
    let dead = null;
    for (const ev of r.iterator) {
        if (ev.type === 'saturated' && ev.dead && P.signals[ev.k].label === 'HMBC 3 9') { dead = ev; break; }
    }
    assert.ok(dead, 'a dead branch at HMBC 3 9');
    assert.deepEqual(dead.atoms.map(i => P.atoms[i].id).sort((a, b) => a - b), [3, 9]);
    assert.equal(dead.remaining, 0);
});

test('step mode in dynamic order: choose events, same solutions as the full run', () => {
    for (const f of ['alpha-pinen-wenige-hmbc.lsd', 'lucy1995-polycarpol.lsd', 'essigester-4j-falle.lsd']) {
        const P = L.buildProblem(L.parseLSD(read(f)));
        const r = L.createRun(P, { trace: true, order: 'dynamic' });
        const types = new Set();
        const smiles = [];
        for (const ev of r.iterator) {
            types.add(ev.type);
            if (ev.type === 'solution') smiles.push(canonical(ev.solution.smiles));
        }
        assert.deepEqual([...new Set(smiles)].sort(), run(read(f), { order: 'dynamic' }).distinct, f);
        assert.ok(types.has('choose'), f);
    }
});

test('LSD list operations GREQ/LEEQ/GRTH/LETH, UNIO/INTE/DIFF, CHAR', () => {
    const text = 'MULT 1 C 3 3\nMULT 2 C 3 2\nMULT 3 C 3 2\nMULT 4 C 3 3\nMULT 5 O 3 0\n' +
        'ELEM L1 O\nGREQ L3 3\nCARB L4\nINTE L3 L4 L5\nPROP L5 0 L1 -\n';
    // carbons 3 and 4 bear no oxygen: only CH3-O-CH2-CH2-CH3 with O on 1 or 2 ... and Et2O is excluded
    const r = run(text);
    assert.deepEqual(r.distinct, ['CCCOC']);
    const ds = L.parseLSD(text);
    assert.deepEqual(ds.warnings, []);
    const again = L.parseLSD(L.writeLSD(ds));
    assert.deepEqual(again.lists, ds.lists);
    const ops = L.parseLSD('MULT 1 C 3 3\nMULT 2 C 3 3\nMULT 3 N 3 0 1\nLEEQ L1 2\nGRTH L2 1\nLETH L3 3\nUNIO L1 3 L4\nDIFF L4 L2 L5\nCHAR L6\nCPOS L7\nCNEG L8\n');
    assert.deepEqual(ops.warnings, []);
    assert.deepEqual(ops.lists.map(l => l.kind), ['LEEQ', 'GRTH', 'LETH', 'UNIO', 'DIFF', 'CHAR', 'CPOS', 'CNEG']);
});

test('notes on LSD path-length rules; messages carry codes for translation', () => {
    const base = 'MULT 1 C 3 3\nMULT 2 C 3 2\nMULT 3 C 3 2\nMULT 4 C 3 3\nHSQC 1 1\nHSQC 2 2\nHSQC 3 3\nHSQC 4 4\n';
    const P1 = L.buildProblem(L.parseLSD(base + 'HMBC 1 4 2 4\n'));
    assert.deepEqual(P1.notes.map(n => n.code), ['lsdHmbcRange']);
    assert.equal(run(base + 'HMBC 1 4 2 4\n').distinct.length, 1, 'WebLucy takes 2 4 literally');
    assert.deepEqual(L.buildProblem(L.parseLSD(base + 'HMBC 1 4 2 4\nELIM 1 4\n')).notes, []);
    assert.deepEqual(L.buildProblem(L.parseLSD(base + 'COSY 1 4 3 5\n')).notes.map(n => n.code), ['lsdCosyRange']);
    try { L.buildProblem(L.parseLSD('MULT 1 C 3 5\nMULT 2 C 3 3\n')); assert.fail('should throw'); } catch (e) {
        assert.equal(e.details[0].code, 'exceedsValence');
        assert.equal(e.details[0].params.id, 1);
    }
    const w = L.parseLSD('FOOO 1\n').warnings[0];
    assert.equal(w.code, 'unknownCommand');
    assert.equal(w.text, 'unknown command "FOOO"');
});
