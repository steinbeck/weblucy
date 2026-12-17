/**
 * WebLucy core: LSD reader/writer, the LUCY structure generator and a SMILES writer.
 *
 * The generator follows MOL.C of LUCY (C. Steinbeck, Bonn 1995):
 *   1. bonds that are certain (BOND, COSY) are preset in the bond matrix,
 *   2. every HMBC cross peak is interpreted as 2J (direct bond) or 3J (one bridging atom),
 *      branches in which an atom gets too many bonds are cut (analyse_coloc),
 *   3. at each leaf a depth-first search fills the remaining cells of the lower triangle
 *      column by column (make_bond),
 *   4. the complete matrix is checked (test_global) and the multiple bonds are distributed
 *      among the sp2/sp atoms.
 * Like MOL, the search works on the sigma skeleton: sp2 atoms have one bond less, sp atoms two.
 *
 * Runs in the browser (window.LucyCore), in a web worker (self.LucyCore) and in Node.
 * (c) 2026 Christoph Steinbeck, MIT License.
 */
(function (root, factory) {
    const api = factory();
    if (typeof module === 'object' && module.exports) module.exports = api;
    else root.LucyCore = api;
})(typeof self !== 'undefined' ? self : this, function () {
    'use strict';

    // ------------------------------------------------------------------ elements

    /** LSD atom symbols with their standard valence. */
    const ELEMENTS = {
        C: { sym: 'C', valence: 4 },
        N: { sym: 'N', valence: 3 },
        N5: { sym: 'N', valence: 5 },
        O: { sym: 'O', valence: 2 },
        S: { sym: 'S', valence: 2 },
        S4: { sym: 'S', valence: 4 },
        S6: { sym: 'S', valence: 6 },
        P: { sym: 'P', valence: 3 },
        P5: { sym: 'P', valence: 5 },
        F: { sym: 'F', valence: 1 },
        Cl: { sym: 'Cl', valence: 1 },
        Br: { sym: 'Br', valence: 1 },
        I: { sym: 'I', valence: 1 },
        Si: { sym: 'Si', valence: 4 },
        B: { sym: 'B', valence: 3 }
    };

    function lookupElement(symbol) {
        if (ELEMENTS[symbol]) return ELEMENTS[symbol];
        const cap = symbol.charAt(0).toUpperCase() + symbol.slice(1).toLowerCase();
        return ELEMENTS[cap] || null;
    }

    /** Valence of an atom with a formal charge (ammonium N+ = 4, alkoxide O- = 1, ...). */
    function chargedValence(el, charge) {
        if (!charge) return el.valence;
        if (['N', 'P', 'O', 'S'].includes(el.sym)) return el.valence + charge;
        return el.valence - Math.abs(charge);
    }

    // ------------------------------------------------------------------ messages

    /**
     * Every message of the core has a code and parameters; the English text is made here,
     * a user interface may translate by code (see js/lucy-ui.js, keys 'core.<code>').
     */
    const MESSAGES = {
        unreadableLine: p => `${p.cmd}: unreadable line "${p.body}"`,
        unreadablePath: p => `${p.cmd}: unreadable path length in "${p.body}"`,
        unknownElementMult: p => `MULT ${p.id}: unknown element "${p.el}"`,
        badHybridisation: p => `MULT ${p.id}: hybridisation must be 1, 2 or 3`,
        atomTwiceMult: p => `MULT ${p.id}: atom defined twice`,
        notSupported: p => `${p.cmd} is not supported by WebLucy and was ignored`,
        unknownCommand: p => `unknown command "${p.cmd}"`,
        filtersNotSupported: () => 'DEFF/FEXP substructure filters are not supported by WebLucy (only ring3/ring4/... filters) and were ignored',
        noAtoms: () => 'no atoms (MULT) defined',
        atomTwice: p => `atom ${p.id} is defined twice`,
        unknownElement: p => `atom ${p.id}: unknown element ${p.el}`,
        exceedsValence: p => `atom ${p.id} (${p.el}): ${p.h} H and hybridisation ${p.hyb} exceed valence ${p.valence}`,
        cannotBind: p => `atom ${p.id} (${p.el}) cannot bind to any other heavy atom`,
        oddPi: () => 'the number of sp2 atoms (plus twice the sp atoms) must be even',
        oddSigma: () => 'the sum of free valences is odd: check H counts and hybridisation',
        tooFewBonds: p => `${p.bonds} bonds are too few to connect ${p.n} atoms`,
        hsqcAtomUndefined: p => `HSQC ${p.c} ${p.h}: atom ${p.c} is not defined`,
        hsqcNoH: p => `HSQC ${p.c} ${p.h}: atom ${p.c} has no H in MULT`,
        hTwice: p => `H ${p.h} is attached to two atoms`,
        hAssumed: p => `${p.what}: H ${p.h} has no HSQC line, assumed to sit on atom ${p.h}`,
        hUnknown: p => `${p.what}: hydrogen ${p.h} is unknown (no HSQC line)`,
        atomUndefined: p => `${p.what}: atom ${p.id} is not defined`,
        selfBond: p => `${p.what}: an atom cannot bind to itself`,
        geminal: p => `${p.what}: both H sit on the same atom (geminal), ignored`,
        oneBond: p => `${p.what}: atom and H belong to the same atom (1J), ignored`,
        listUndefinedBefore: p => `${p.what}: list ${p.list} is not defined before`,
        listUndefined: p => `${p.what}: list ${p.list} is not defined`,
        lsdHmbcRange: p => `${p.what}: LSD would allow this correlation only up to 3 bonds, because the file has no ELIM command; WebLucy takes the path length as written`,
        lsdCosyRange: p => `${p.what}: LSD counts a COSY correlation beyond 4 bonds as one of the ELIM exceptions; WebLucy does not`
    };

    function message(code, params) {
        const p = params || {};
        return { code, params: p, text: MESSAGES[code](p) };
    }

    function errorFrom(list) {
        const e = new Error(list.map(m => m.text).join('\n'));
        e.details = list;
        return e;
    }

    // ------------------------------------------------------------------ LSD reader

    function emptyDataset() {
        return {
            header: [],      // comment lines before the first command
            atoms: [],       // {id, el, hyb, h, charge, comment}
            hsqc: [],        // {c, h, comment}
            hmbc: [],        // {c: [ids], h: [ids], min, max, comment, line}
            cosy: [],        // {h1: [ids], h2: [ids], min, max, comment, line}
            bonds: [],       // {a, b, comment}
            elim: null,      // {n, b}
            shix: {},        // atom id -> 13C (or X) shift
            shih: {},        // H id -> 1H shift
            lists: [],       // {name, kind, args: []} in file order
            props: [],       // {target: id | 'Ln', n, list: 'Ln', sign}
            minRing: 3,      // smallest allowed ring (from DEFF ring filters + FEXP)
            keep: [],        // recognised but irrelevant commands, kept for writing back
            warnings: []     // {line, text}
        };
    }

    function tokenize(s) {
        const out = [];
        const re = /\(([^)]*)\)|(\S+)/g;
        let m;
        while ((m = re.exec(s)) !== null) {
            if (m[1] !== undefined) out.push(m[1].trim().split(/\s+/).filter(Boolean));
            else out.push(m[2]);
        }
        return out;
    }

    function toInt(tok) {
        if (Array.isArray(tok)) return NaN;
        return /^-?\d+$/.test(tok) ? parseInt(tok, 10) : NaN;
    }

    function toIdList(tok) {
        const arr = Array.isArray(tok) ? tok : [tok];
        const ids = arr.map(toInt);
        return ids.some(isNaN) ? null : ids;
    }

    const LIST_KINDS_0 = ['CARB', 'HETE', 'SP3', 'SP2', 'SP', 'FULL', 'QUAT', 'CH', 'CH2', 'CH3'];
    const IGNORED_SILENTLY = ['DUPL', 'MAXS', 'MAXT', 'CNTD', 'BRUL', 'DISP', 'HIST', 'ENTR', 'STEP', 'WORK',
        'MLEV', 'EXIT', 'SUBS', 'FILT', 'VALE', 'CCLA', 'COUF', 'STOF'];
    const UNSUPPORTED = ['SSTR', 'LINK', 'SKEL', 'ASGN'];
    const LIST_KINDS_CHARGE = ['CHAR', 'CPOS', 'CNEG'];
    const LIST_KINDS_INDEX = ['GREQ', 'LEEQ', 'GRTH', 'LETH'];   // Ln and an atom number
    const LIST_KINDS_SET = ['UNIO', 'INTE', 'DIFF'];             // list/atom, list/atom, result Ln

    /**
     * The only substructure filters WebLucy understands are LSD's ring filters
     * (Filters/ring3, ring4, ...) combined as FEXP "NOT F1 AND NOT F2 ...": they set the
     * smallest allowed ring size. Returns that size, or null when the expression is something else.
     */
    function ringFilterMinRing(deff, fexp) {
        if (!fexp) return null;
        const terms = fexp.replace(/"/g, '').trim().split(/\s+AND\s+/i);
        const sizes = [];
        for (const t of terms) {
            const m = /^NOT\s+(F\d+)$/i.exec(t.trim());
            if (!m) return null;
            const d = deff.find(x => x.name.toUpperCase() === m[1].toUpperCase());
            const r = d && /ring(\d+)$/i.exec(d.path.replace(/"/g, ''));
            if (!r) return null;
            sizes.push(parseInt(r[1], 10));
        }
        sizes.sort((a, b) => a - b);
        for (let k = 0; k < sizes.length; k++) if (sizes[k] !== 3 + k) return null;
        return 3 + sizes.length;
    }

    /**
     * Read an LSD input file. Unknown or unsupported commands are reported in ds.warnings,
     * nothing is thrown: the user sees what was understood.
     */
    function parseLSD(text) {
        const ds = emptyDataset();
        let seenCommand = false;
        const deff = [];
        let fexp = null;
        String(text).split(/\r?\n/).forEach((raw, li) => {
            const lineNo = li + 1;
            const sc = raw.indexOf(';');
            const comment = sc >= 0 ? raw.slice(sc + 1).trim() : '';
            const body = (sc >= 0 ? raw.slice(0, sc) : raw).trim();
            if (!body) {
                if (!seenCommand && comment) ds.header.push(comment);
                return;
            }
            seenCommand = true;
            const t = tokenize(body);
            const cmd = String(t[0]).toUpperCase();
            const warn = (code, params) => ds.warnings.push(Object.assign({ line: lineNo }, message(code, params)));
            const n = (k) => toInt(t[k]);
            switch (cmd) {
                case 'MULT': {
                    const id = n(1), el = t[2], hyb = n(3), h = n(4);
                    const charge = t.length > 5 ? n(5) : 0;
                    if ([id, hyb, h, charge].some(isNaN) || typeof el !== 'string') {
                        warn('unreadableLine', { cmd: 'MULT', body });
                        return;
                    }
                    if (!lookupElement(el)) warn('unknownElementMult', { id, el });
                    if (![1, 2, 3].includes(hyb)) warn('badHybridisation', { id });
                    if (ds.atoms.some(a => a.id === id)) warn('atomTwiceMult', { id });
                    ds.atoms.push({ id, el, hyb, h, charge, comment });
                    return;
                }
                case 'HSQC':
                case 'HMQC': {
                    const c = n(1), h = n(2);
                    if (isNaN(c) || isNaN(h)) { warn('unreadableLine', { cmd: cmd, body }); return; }
                    ds.hsqc.push({ c, h, comment });
                    return;
                }
                case 'HMBC':
                case 'COSY': {
                    const a = toIdList(t[1]), b = toIdList(t[2]);
                    if (!a || !b) { warn('unreadableLine', { cmd: cmd, body }); return; }
                    const min = t.length > 3 ? n(3) : null;
                    const max = t.length > 4 ? n(4) : null;
                    if ((min !== null && isNaN(min)) || (max !== null && isNaN(max))) {
                        warn('unreadablePath', { cmd, body });
                        return;
                    }
                    if (cmd === 'HMBC') ds.hmbc.push({ c: a, h: b, min, max, comment, line: lineNo });
                    else ds.cosy.push({ h1: a, h2: b, min, max, comment, line: lineNo });
                    return;
                }
                case 'BOND': {
                    const a = n(1), b = n(2);
                    if (isNaN(a) || isNaN(b)) { warn('unreadableLine', { cmd: 'BOND', body }); return; }
                    ds.bonds.push({ a, b, comment });
                    return;
                }
                case 'ELIM': {
                    const cnt = n(1), b = n(2);
                    if (isNaN(cnt) || isNaN(b)) { warn('unreadableLine', { cmd: 'ELIM', body }); return; }
                    ds.elim = { n: cnt, b };
                    return;
                }
                case 'SHIX': {
                    const id = n(1), v = parseFloat(t[2]);
                    if (isNaN(id) || isNaN(v)) { warn('unreadableLine', { cmd: 'SHIX', body }); return; }
                    ds.shix[id] = v;
                    return;
                }
                case 'SHIH': {
                    const id = n(1), v = parseFloat(t[2]);
                    if (isNaN(id) || isNaN(v)) { warn('unreadableLine', { cmd: 'SHIH', body }); return; }
                    ds.shih[id] = v;
                    return;
                }
                case 'LIST': {
                    const ids = t.slice(2).map(toInt);
                    if (!/^L\d+$/i.test(t[1]) || ids.some(isNaN)) { warn('unreadableLine', { cmd: 'LIST', body }); return; }
                    ds.lists.push({ name: t[1].toUpperCase(), kind: 'LIST', args: ids });
                    return;
                }
                case 'ELEM': {
                    if (!/^L\d+$/i.test(t[1]) || typeof t[2] !== 'string') { warn('unreadableLine', { cmd: 'ELEM', body }); return; }
                    ds.lists.push({ name: t[1].toUpperCase(), kind: 'ELEM', args: [t[2]] });
                    return;
                }
                case 'PROP': {
                    const target = /^L\d+$/i.test(t[1]) ? t[1].toUpperCase() : n(1);
                    const cnt = n(2);
                    const list = typeof t[3] === 'string' ? t[3].toUpperCase() : null;
                    const sign = t[4] === '+' || t[4] === '-' ? t[4] : null;
                    if ((typeof target === 'number' && isNaN(target)) || isNaN(cnt) || !list || !/^L\d+$/.test(list)) {
                        warn('unreadableLine', { cmd: 'PROP', body });
                        return;
                    }
                    ds.props.push({ target, n: cnt, list, sign, comment });
                    return;
                }
                default:
                    if (LIST_KINDS_CHARGE.includes(cmd)) {
                        if (!/^L\d+$/i.test(t[1])) { warn('unreadableLine', { cmd: cmd, body }); return; }
                        ds.lists.push({ name: t[1].toUpperCase(), kind: cmd, args: [] });
                        return;
                    }
                    if (LIST_KINDS_INDEX.includes(cmd)) {
                        if (!/^L\d+$/i.test(t[1]) || isNaN(n(2))) { warn('unreadableLine', { cmd: cmd, body }); return; }
                        ds.lists.push({ name: t[1].toUpperCase(), kind: cmd, args: [n(2)] });
                        return;
                    }
                    if (LIST_KINDS_SET.includes(cmd)) {
                        const ref = (x) => (typeof x === 'string' && /^L\d+$/i.test(x) ? x.toUpperCase() : toInt(x));
                        const a = ref(t[1]), b = ref(t[2]);
                        if (typeof t[3] !== 'string' || !/^L\d+$/i.test(t[3]) || (typeof a === 'number' && isNaN(a)) || (typeof b === 'number' && isNaN(b))) {
                            warn('unreadableLine', { cmd: cmd, body });
                            return;
                        }
                        ds.lists.push({ name: t[3].toUpperCase(), kind: cmd, args: [a, b] });
                        return;
                    }
                    if (LIST_KINDS_0.includes(cmd)) {
                        if (!/^L\d+$/i.test(t[1])) { warn('unreadableLine', { cmd: cmd, body }); return; }
                        ds.lists.push({ name: t[1].toUpperCase(), kind: cmd, args: [] });
                        return;
                    }
                    if (cmd === 'BRUL') { ds.brul = n(1); return; }
                    if (cmd === 'DEFF') {
                        const m = /^\S+\s+(F\d+)\s+(.+)$/i.exec(body);
                        if (m) deff.push({ name: m[1], path: m[2].trim(), raw: raw.trim(), line: lineNo });
                        else warn('unreadableLine', { cmd: 'DEFF', body });
                        return;
                    }
                    if (cmd === 'FEXP') {
                        fexp = { expr: body.replace(/^\S+\s+/, ''), raw: raw.trim(), line: lineNo };
                        return;
                    }
                    if (IGNORED_SILENTLY.includes(cmd)) { ds.keep.push(raw.trim()); return; }
                    if (UNSUPPORTED.includes(cmd)) {
                        warn('notSupported', { cmd });
                        ds.keep.push(raw.trim());
                        return;
                    }
                    warn('unknownCommand', { cmd: t[0] });
            }
        });
        if (deff.length || fexp) {
            const mr = ringFilterMinRing(deff, fexp && fexp.expr);
            if (mr) ds.minRing = mr;
            else {
                ds.warnings.push(Object.assign({ line: (fexp || deff[0]).line }, message('filtersNotSupported')));
                deff.forEach(d => ds.keep.push(d.raw));
                if (fexp) ds.keep.push(fexp.raw);
            }
        }
        return ds;
    }

    // ------------------------------------------------------------------ LSD writer

    function fmtIds(ids) {
        return ids.length === 1 ? String(ids[0]) : `(${ids.join(' ')})`;
    }

    function withComment(s, comment) {
        return comment ? `${s.padEnd(18)} ; ${comment}` : s;
    }

    /** Write a dataset back as LSD text. */
    function writeLSD(ds) {
        const out = [];
        ds.header.forEach(c => out.push(`; ${c}`));
        if (ds.header.length) out.push('');
        [...ds.atoms].sort((a, b) => a.id - b.id).forEach(a => {
            const ch = a.charge ? ` ${a.charge}` : '';
            out.push(withComment(`MULT ${a.id} ${a.el} ${a.hyb} ${a.h}${ch}`, a.comment));
        });
        if (ds.hsqc.length) out.push('');
        ds.hsqc.forEach(x => out.push(withComment(`HSQC ${x.c} ${x.h}`, x.comment)));
        const shix = Object.keys(ds.shix);
        const shih = Object.keys(ds.shih);
        if (shix.length || shih.length) out.push('');
        shix.forEach(id => out.push(`SHIX ${id} ${ds.shix[id]}`));
        shih.forEach(id => out.push(`SHIH ${id} ${ds.shih[id]}`));
        if (ds.bonds.length) out.push('');
        ds.bonds.forEach(b => out.push(withComment(`BOND ${b.a} ${b.b}`, b.comment)));
        if (ds.cosy.length) out.push('');
        ds.cosy.forEach(c => {
            const r = c.min !== null ? ` ${c.min}` + (c.max !== null ? ` ${c.max}` : '') : '';
            out.push(withComment(`COSY ${fmtIds(c.h1)} ${fmtIds(c.h2)}${r}`, c.comment));
        });
        if (ds.hmbc.length) out.push('');
        ds.hmbc.forEach(c => {
            const r = c.min !== null ? ` ${c.min}` + (c.max !== null ? ` ${c.max}` : '') : '';
            out.push(withComment(`HMBC ${fmtIds(c.c)} ${fmtIds(c.h)}${r}`, c.comment));
        });
        if (ds.elim) out.push('', `ELIM ${ds.elim.n} ${ds.elim.b}`);
        if (ds.brul === 0) out.push('', 'BRUL 0');
        if (ds.minRing > 3) {
            out.push('', `; rings smaller than ${ds.minRing} are forbidden (LSD ring filters)`);
            const names = [];
            for (let r = 3; r < ds.minRing; r++) {
                names.push(`F${r - 2}`);
                out.push(`DEFF F${r - 2} "Filters/ring${r}"`);
            }
            out.push(`FEXP "${names.map(x => 'NOT ' + x).join(' AND ')}"`);
        }
        if (ds.lists.length || ds.props.length) out.push('');
        ds.lists.forEach(l => {
            const pad = l.kind.length < 4 ? l.kind.padEnd(4) : l.kind;
            if (LIST_KINDS_SET.includes(l.kind)) out.push(`${pad} ${l.args[0]} ${l.args[1]} ${l.name}`);
            else out.push(`${pad} ${l.name}${l.args.length ? ' ' + l.args.join(' ') : ''}`);
        });
        ds.props.forEach(p => out.push(withComment(`PROP ${p.target} ${p.n} ${p.list}${p.sign ? ' ' + p.sign : ''}`, p.comment)));
        if (ds.keep.length) out.push('', ...ds.keep);
        return out.join('\n') + '\n';
    }

    /** A fresh dataset for a molecular formula: carbons first, then the heteroatoms (LSD habit). */
    function datasetFromFormula(formula) {
        const counts = parseFormula(formula);
        const ds = emptyDataset();
        let id = 1;
        const order = Object.keys(counts).filter(e => e !== 'H')
            .sort((a, b) => (a === 'C' ? -1 : b === 'C' ? 1 : 0));
        for (const el of order) {
            if (!lookupElement(el)) throw new Error(`unknown element ${el}`);
            for (let k = 0; k < counts[el]; k++) ds.atoms.push({ id: id++, el, hyb: 3, h: 0, charge: 0, comment: '' });
        }
        ds.header.push(`${formula}`);
        return { dataset: ds, totalH: counts.H || 0 };
    }

    function parseFormula(formula) {
        const counts = {};
        const re = /([A-Z][a-z]?)(\d*)/g;
        let m;
        const cleaned = String(formula).replace(/\s+/g, '');
        let consumed = 0;
        while ((m = re.exec(cleaned)) !== null) {
            if (m.index !== consumed) throw new Error(`cannot read formula at "${cleaned.slice(consumed)}"`);
            consumed = re.lastIndex;
            counts[m[1]] = (counts[m[1]] || 0) + (m[2] ? parseInt(m[2], 10) : 1);
        }
        if (consumed !== cleaned.length || !cleaned) throw new Error(`cannot read formula "${formula}"`);
        return counts;
    }

    // ------------------------------------------------------------------ problem

    /**
     * Translate a dataset into the generator's problem: atoms with sigma valence,
     * fixed bonds, and correlation signals as heavy-atom distance ranges.
     * Throws an Error with a readable message when the data cannot be used.
     */
    function buildProblem(ds, options) {
        const opts = Object.assign({ minRing: ds.minRing || 3, noHeteroHetero: false, bredt: ds.brul !== 0 }, options || {});
        const errors = [];
        const notes = [];
        const atoms = [...ds.atoms].sort((a, b) => a.id - b.id);
        if (atoms.length < 1) throw errorFrom([message('noAtoms')]);
        const idx = new Map();
        atoms.forEach((a, i) => {
            if (idx.has(a.id)) errors.push(message('atomTwice', { id: a.id }));
            idx.set(a.id, i);
        });
        const A = atoms.map(a => {
            const el = lookupElement(a.el);
            if (!el) { errors.push(message('unknownElement', { id: a.id, el: a.el })); return null; }
            const valence = chargedValence(el, a.charge || 0);
            const pi = a.hyb === 2 ? 1 : a.hyb === 1 ? 2 : 0;
            const sigma = valence - a.h - pi;
            if (sigma < 0) errors.push(message('exceedsValence', { id: a.id, el: a.el, h: a.h, hyb: 'sp' + (a.hyb === 3 ? '3' : a.hyb === 2 ? '2' : ''), valence }));
            return {
                id: a.id, el: a.el, sym: el.sym, hyb: a.hyb, h: a.h, charge: a.charge || 0,
                valence, pi, sigma, hetero: el.sym !== 'C', shift: ds.shix[a.id], comment: a.comment || ''
            };
        });
        if (errors.length) throw errorFrom(errors);
        const N = A.length;
        if (N >= 2) A.forEach(a => {
            if (a.sigma === 0) errors.push(message('cannotBind', { id: a.id, el: a.el }));
        });
        const piSum = A.reduce((s, a) => s + a.pi, 0);
        if (piSum % 2) errors.push(message('oddPi'));
        const sigmaSum = A.reduce((s, a) => s + a.sigma, 0);
        if (sigmaSum % 2) errors.push(message('oddSigma'));
        if (sigmaSum / 2 < N - 1) errors.push(message('tooFewBonds', { bonds: sigmaSum / 2, n: N }));

        // hydrogen owners from HSQC
        const hOwner = new Map();
        for (const x of ds.hsqc) {
            if (!idx.has(x.c)) { errors.push(message('hsqcAtomUndefined', { c: x.c, h: x.h })); continue; }
            if (A[idx.get(x.c)].h === 0) notes.push(message('hsqcNoH', { c: x.c, h: x.h }));
            if (hOwner.has(x.h) && hOwner.get(x.h) !== idx.get(x.c)) errors.push(message('hTwice', { h: x.h }));
            hOwner.set(x.h, idx.get(x.c));
        }
        const owner = (hid, what) => {
            if (hOwner.has(hid)) return hOwner.get(hid);
            if (idx.has(hid) && A[idx.get(hid)].h > 0) {
                notes.push(message('hAssumed', { what, h: hid }));
                return idx.get(hid);
            }
            errors.push(message('hUnknown', { what, h: hid }));
            return -1;
        };
        const atomIndex = (id, what) => {
            if (!idx.has(id)) { errors.push(message('atomUndefined', { what, id })); return -1; }
            return idx.get(id);
        };

        const fixed = [];   // {i, j, origin: 'BOND'|'COSY', label}
        const fixedKey = new Set();
        const addFixed = (i, j, origin, label) => {
            if (i < 0 || j < 0) return;
            if (i === j) { errors.push(message('selfBond', { what: label })); return; }
            const k = i < j ? `${i}-${j}` : `${j}-${i}`;
            if (fixedKey.has(k)) return;
            fixedKey.add(k);
            fixed.push({ i, j, origin, label });
        };
        ds.bonds.forEach(b => addFixed(atomIndex(b.a, `BOND ${b.a} ${b.b}`), atomIndex(b.b, `BOND ${b.a} ${b.b}`), 'BOND', `BOND ${b.a} ${b.b}`));

        const signals = [];
        const elimBudget = ds.elim ? ds.elim.n : 0;
        const elimMaxJ = ds.elim ? (ds.elim.b === 0 ? Infinity : ds.elim.b) : 0;

        ds.cosy.forEach(c => {
            const label = `COSY ${fmtIds(c.h1)} ${fmtIds(c.h2)}` + (c.min !== null ? ` ${c.min}` : '') + (c.max !== null ? ` ${c.max}` : '');
            const pairs = [];
            for (const h1 of c.h1) for (const h2 of c.h2) {
                const a = owner(h1, label), b = owner(h2, label);
                if (a < 0 || b < 0) continue;
                if (a === b) { notes.push(message('geminal', { what: label })); continue; }
                pairs.push([a, b]);
            }
            if (!pairs.length) return;
            const minJ = c.min !== null ? Math.max(3, c.min) : 3;
            const maxJ = c.max === null ? (c.min !== null ? minJ : 3) : (c.max === 0 ? Infinity : c.max);
            if (maxJ > 4) notes.push(message('lsdCosyRange', { what: label }));
            const simple = pairs.length === 1 && minJ === 3 && maxJ === 3;
            if (simple && !(elimBudget > 0 && c.min === null)) {
                addFixed(pairs[0][0], pairs[0][1], 'COSY', label);
                return;
            }
            signals.push({
                kind: 'COSY', label, pairs, dmin: minJ - 2, dmax: maxJ - 2, jOffset: 2,
                // LSD: an eliminated COSY correlation runs through 5J up to (ELIM P2 + 1)J,
                // i.e. its heavy atoms are 3 to P2 - 1 bonds apart, as for HMBC
                eliminable: c.min === null, elimMin: 3, elimMax: elimMaxJ === Infinity ? Infinity : elimMaxJ + 1 - 2
            });
        });

        const lsdElim = !!(ds.elim && ds.elim.n > 0);
        ds.hmbc.forEach(c => {
            const label = `HMBC ${fmtIds(c.c)} ${fmtIds(c.h)}` + (c.min !== null ? ` ${c.min}` : '') + (c.max !== null ? ` ${c.max}` : '');
            const pairs = [];
            for (const cid of c.c) for (const hid of c.h) {
                const a = atomIndex(cid, label), b = owner(hid, label);
                if (a < 0 || b < 0) continue;
                if (a === b) { notes.push(message('oneBond', { what: label })); continue; }
                pairs.push([a, b]);
            }
            if (!pairs.length) return;
            const minJ = c.min !== null ? Math.max(2, c.min) : 2;
            const maxJ = c.max === null ? (c.min !== null ? minJ : 3) : (c.max === 0 ? Infinity : c.max);
            if (maxJ > 3 && !lsdElim) notes.push(message('lsdHmbcRange', { what: label }));
            signals.push({
                kind: 'HMBC', label, pairs, dmin: minJ - 1, dmax: maxJ - 1, jOffset: 1,
                eliminable: c.min === null, elimMin: 3, elimMax: elimMaxJ === Infinity ? Infinity : elimMaxJ - 1
            });
        });

        // atom lists and PROP
        const listMap = new Map();
        for (const l of ds.lists) {
            let set;
            switch (l.kind) {
                case 'LIST': set = l.args.filter(id => idx.has(id)).map(id => idx.get(id)); break;
                case 'ELEM': set = A.map((a, i) => (a.sym === (lookupElement(l.args[0]) || {}).sym ? i : -1)).filter(i => i >= 0); break;
                case 'CARB': set = A.map((a, i) => (a.sym === 'C' ? i : -1)).filter(i => i >= 0); break;
                case 'HETE': set = A.map((a, i) => (a.sym !== 'C' ? i : -1)).filter(i => i >= 0); break;
                case 'SP3': set = A.map((a, i) => (a.hyb === 3 ? i : -1)).filter(i => i >= 0); break;
                case 'SP2': set = A.map((a, i) => (a.hyb === 2 ? i : -1)).filter(i => i >= 0); break;
                case 'SP': set = A.map((a, i) => (a.hyb === 1 ? i : -1)).filter(i => i >= 0); break;
                case 'FULL': set = A.map((a, i) => i); break;
                case 'QUAT': set = A.map((a, i) => (a.sym === 'C' && a.h === 0 ? i : -1)).filter(i => i >= 0); break;
                case 'CH': set = A.map((a, i) => (a.sym === 'C' && a.h === 1 ? i : -1)).filter(i => i >= 0); break;
                case 'CH2': set = A.map((a, i) => (a.sym === 'C' && a.h === 2 ? i : -1)).filter(i => i >= 0); break;
                case 'CH3': set = A.map((a, i) => (a.sym === 'C' && a.h === 3 ? i : -1)).filter(i => i >= 0); break;
                case 'CHAR': set = A.map((a, i) => (a.charge ? i : -1)).filter(i => i >= 0); break;
                case 'CPOS': set = A.map((a, i) => (a.charge > 0 ? i : -1)).filter(i => i >= 0); break;
                case 'CNEG': set = A.map((a, i) => (a.charge < 0 ? i : -1)).filter(i => i >= 0); break;
                case 'GREQ': set = A.map((a, i) => (a.id >= l.args[0] ? i : -1)).filter(i => i >= 0); break;
                case 'LEEQ': set = A.map((a, i) => (a.id <= l.args[0] ? i : -1)).filter(i => i >= 0); break;
                case 'GRTH': set = A.map((a, i) => (a.id > l.args[0] ? i : -1)).filter(i => i >= 0); break;
                case 'LETH': set = A.map((a, i) => (a.id < l.args[0] ? i : -1)).filter(i => i >= 0); break;
                case 'UNIO': case 'INTE': case 'DIFF': {
                    const resolve = (x) => {
                        if (typeof x === 'string') {
                            if (!listMap.has(x)) { errors.push(message('listUndefinedBefore', { what: `${l.kind} … ${l.name}`, list: x })); return []; }
                            return listMap.get(x);
                        }
                        if (!idx.has(x)) { errors.push(message('atomUndefined', { what: `${l.kind} … ${l.name}`, id: x })); return []; }
                        return [idx.get(x)];
                    };
                    const a = resolve(l.args[0]), b = resolve(l.args[1]);
                    if (l.kind === 'UNIO') set = [...new Set(a.concat(b))].sort((x, y) => x - y);
                    else if (l.kind === 'INTE') set = a.filter(x => b.includes(x));
                    else set = a.filter(x => !b.includes(x));
                    break;
                }
                default: set = [];
            }
            listMap.set(l.name, set);
        }
        const props = [];
        for (const p of ds.props) {
            const label = `PROP ${p.target} ${p.n} ${p.list}${p.sign ? ' ' + p.sign : ''}`;
            if (!listMap.has(p.list)) { errors.push(message('listUndefined', { what: label, list: p.list })); continue; }
            const members = new Uint8Array(N);
            listMap.get(p.list).forEach(i => { members[i] = 1; });
            let targets;
            if (typeof p.target === 'string') {
                if (!listMap.has(p.target)) { errors.push(message('listUndefined', { what: label, list: p.target })); continue; }
                targets = listMap.get(p.target);
            } else {
                const t = atomIndex(p.target, label);
                if (t < 0) continue;
                targets = [t];
            }
            for (const t of targets) props.push({ atom: t, members, n: p.n, sign: p.sign, label });
        }

        if (errors.length) throw errorFrom(errors);
        return {
            n: N, atoms: A, fixed, signals, props,
            elim: { budget: elimBudget },
            minRing: opts.minRing || 3,
            noHeteroHetero: !!opts.noHeteroHetero,
            bredt: !!opts.bredt,
            notes,
            formula: formulaOf(A)
        };
    }

    function formulaOf(A) {
        const counts = {};
        let H = 0;
        A.forEach(a => { counts[a.sym] = (counts[a.sym] || 0) + 1; H += a.h; });
        const order = ['C'].concat(Object.keys(counts).filter(s => s !== 'C').sort());
        let s = '';
        for (const sym of order) {
            if (!counts[sym]) continue;
            s += sym + (counts[sym] > 1 ? counts[sym] : '');
            if (sym === 'C' && H) s += 'H' + (H > 1 ? H : '');
        }
        if (!counts.C && H) s = 'H' + (H > 1 ? H : '') + s;
        return s;
    }

    /** Double bond equivalents from the heavy atoms and their H counts. */
    function dbe(A) {
        // rings + pi bonds = (sum over atoms of (valence - 2)) / 2 + 1 - H/2
        let s = 0;
        let H = 0;
        A.forEach(a => { s += a.valence - 2; H += a.h; });
        return (s - H) / 2 + 1;
    }

    // ------------------------------------------------------------------ generator

    const REASONS = {
        valence: 'valence',          // an atom would get too many bonds
        hetero: 'heteroHetero',      // bond between two heteroatoms is forbidden
        ring: 'ringSize',            // ring smaller than allowed
        prop: 'prop',                // PROP condition violated
        capacity: 'capacity',        // atom can no longer reach its valence
        pi: 'pi',                    // sp2/sp atom without partner for its multiple bond
        tooClose: 'tooClose',        // atoms already closer than the correlation allows
        disconnected: 'disconnected',
        signal: 'signal',
        noPi: 'noPiAssignment',
        bredt: 'bredt',              // double bond at a bridgehead of a small bicyclic (LSD BRUL)
        saturated: 'saturated',      // both ends of a correlation are saturated and too far apart
        deadSignal: 'deadSignal',    // a signal not yet interpreted has no possible interpretation left
        duplicate: 'duplicate'
    };

    const ORIGIN = { NONE: 0, BOND: 1, COSY: 2, HMBC: 3, GEN: 4 };

    /**
     * Create a run of the LUCY generator.
     * Returns {state, iterator}. Calling iterator.next() advances the search; the yielded
     * values are events. With options.trace = false only 'solution', 'progress' and 'done'
     * events are yielded, which is what the web worker uses.
     */
    function createRun(P, options) {
        const opts = Object.assign({
            trace: true,              // yield fine-grained events for the step mode
            skipSatisfied: true,      // a signal already satisfied by present bonds needs no new bonds
            precheckSaturated: true,  // drop interpretations that need a new bond at an atom that is already saturated
                                      // (MOL 1995 set the bonds of every interpretation first and checked afterwards)
            memoLeaves: true,         // do not complete the same partial matrix twice
            dedupLabelled: true,      // report each labelled structure once
            allPiVariants: false,     // all ways to place the double bonds on one skeleton (LSD and LUCY: one)
            order: 'file',            // 'file': signals in input order (LUCY, step mode); 'dynamic': most constrained first
            progressEvery: 20000,     // nodes between progress events
            maxSolutions: Infinity
        }, options || {});
        const N = P.n;
        const A = P.atoms;
        const sigma = Int16Array.from(A.map(a => a.sigma));
        const piNeed = Int8Array.from(A.map(a => a.pi));
        const hetero = Uint8Array.from(A.map(a => (a.hetero ? 1 : 0)));
        const bond = new Uint8Array(N * N);
        const origin = new Uint8Array(N * N);
        const sum = new Int16Array(N);
        const propsByAtom = Array.from({ length: N }, () => []);
        P.props.forEach(p => propsByAtom[p.atom].push(p));

        const counters = {
            interpretations: 0, rejectedInterpretations: 0, satisfiedSignals: 0, skippedSaturated: 0,
            leaves: 0, repeatedLeaves: 0, repeatedBranches: 0, nodes: 0, prunedNodes: 0,
            completed: 0, rejectedComplete: 0, solutions: 0, duplicateSolutions: 0,
            reasons: {}
        };
        const state = {
            n: N, bond, origin, sum,
            phase: 'start',            // 'interpret' | 'complete' | 'finish' | 'done'
            choices: [],               // per signal: {k, option, ok, reason} of the current path
            signalIndex: -1,
            cell: null,                // [i, j] currently examined in the completion
            counters,
            finished: false,
            stoppedEarly: false
        };
        const count = (r) => { counters.reasons[r] = (counters.reasons[r] || 0) + 1; };

        const at = (i, j) => i * N + j;
        function setBond(i, j, o) {
            bond[at(i, j)] = 1; bond[at(j, i)] = 1;
            origin[at(i, j)] = o; origin[at(j, i)] = o;
            sum[i]++; sum[j]++;
        }
        function unsetBond(i, j) {
            bond[at(i, j)] = 0; bond[at(j, i)] = 0;
            origin[at(i, j)] = 0; origin[at(j, i)] = 0;
            sum[i]--; sum[j]--;
        }

        const distBuf = new Int16Array(N);
        const queue = new Int16Array(N);
        /** Shortest path length (in bonds) from a to b in the present graph, Infinity if none. */
        function distance(a, b, limit) {
            if (a === b) return 0;
            distBuf.fill(-1);
            distBuf[a] = 0;
            let head = 0, tail = 0;
            queue[tail++] = a;
            const lim = limit === undefined ? N : limit;
            while (head < tail) {
                const u = queue[head++];
                const du = distBuf[u];
                if (du >= lim) continue;
                const row = u * N;
                for (let v = 0; v < N; v++) {
                    if (bond[row + v] && distBuf[v] < 0) {
                        distBuf[v] = du + 1;
                        if (v === b) return du + 1;
                        queue[tail++] = v;
                    }
                }
            }
            return Infinity;
        }

        function countIn(a, members) {
            let c = 0;
            const row = a * N;
            for (let v = 0; v < N; v++) if (bond[row + v] && members[v]) c++;
            return c;
        }

        /** Upper-bound part of PROP: can only become worse when bonds are added. */
        function propUpperOk(a) {
            for (const p of propsByAtom[a]) {
                if (p.n === 0 && !p.sign) {               // all neighbours in list
                    const row = a * N;
                    for (let v = 0; v < N; v++) if (bond[row + v] && !p.members[v]) return false;
                } else if (p.sign === '-' || !p.sign) {
                    if (countIn(a, p.members) > p.n) return false;
                }
            }
            return true;
        }

        function propFinalOk(a) {
            for (const p of propsByAtom[a]) {
                const c = countIn(a, p.members);
                if (p.n === 0 && !p.sign) continue;       // checked by propUpperOk
                if (p.sign === '+' ? c < p.n : p.sign === '-' ? c > p.n : c !== p.n) return false;
            }
            return propUpperOk(a);
        }

        /** Can a new bond i-j be added? Returns null or {reason, atom}. */
        function bondProblem(i, j) {
            if (sum[i] + 1 > sigma[i]) return { reason: REASONS.valence, atom: i };
            if (sum[j] + 1 > sigma[j]) return { reason: REASONS.valence, atom: j };
            if (P.noHeteroHetero && hetero[i] && hetero[j]) return { reason: REASONS.hetero, atom: i, other: j };
            if (P.minRing > 3) {
                const d = distance(i, j, P.minRing - 2);
                if (d !== Infinity && d + 1 < P.minRing) return { reason: REASONS.ring, size: d + 1, atom: i, other: j };
            }
            return null;
        }

        function tryBond(i, j, o) {
            const pr = bondProblem(i, j);
            if (pr) return pr;
            setBond(i, j, o);
            if (propsByAtom[i].length && !propUpperOk(i)) { unsetBond(i, j); return { reason: REASONS.prop, atom: i }; }
            if (propsByAtom[j].length && !propUpperOk(j)) { unsetBond(i, j); return { reason: REASONS.prop, atom: j }; }
            return null;
        }

        // ---- preset bonds
        let presetProblem = null;
        for (const f of P.fixed) {
            if (bond[at(f.i, f.j)]) continue;
            const pr = tryBond(f.i, f.j, f.origin === 'COSY' ? ORIGIN.COSY : ORIGIN.BOND);
            if (pr) { presetProblem = Object.assign({ label: f.label }, pr); break; }
        }

        // ---- interpretation options of a signal
        function optionsOf(s, elimLeft) {
            const list = [];
            for (const [a, b] of s.pairs) {
                if (s.dmin <= 1 && s.dmax >= 1) list.push({ d: 1, path: [a, b], a, b });
                if (s.dmin <= 2 && s.dmax >= 2) {
                    for (let x = 0; x < N; x++) if (x !== a && x !== b) list.push({ d: 2, path: [a, x, b], a, b });
                }
                if (s.dmin <= 3 && s.dmax >= 3) {
                    for (let x = 0; x < N; x++) {
                        if (x === a || x === b) continue;
                        for (let y = 0; y < N; y++) {
                            if (y === a || y === b || y === x) continue;
                            list.push({ d: 3, path: [a, x, y, b], a, b });
                        }
                    }
                }
            }
            if (s.dmax > 3) list.push({ d: Infinity, path: null, later: true });
            if (s.eliminable && elimLeft > 0) list.push({ d: Infinity, path: null, elim: true });
            return list;
        }

        const mode = new Array(P.signals.length).fill('normal');

        /**
         * An interpretation needs a new bond at an end atom of the correlation unless the first (last)
         * bond of its path is already there. If that end atom is saturated, the interpretation is
         * impossible and need not be tried.
         */
        function endpointsFree(o) {
            if (!o.path) return true;
            const p = o.path;
            const a = p[0], b = p[p.length - 1];
            if (sum[a] >= sigma[a] && !bond[at(a, p[1])]) return false;
            if (sum[b] >= sigma[b] && !bond[at(b, p[p.length - 2])]) return false;
            return true;
        }   // 'normal' | 'elim'

        function signalOk(k) {
            const s = P.signals[k];
            const lo = mode[k] === 'elim' ? s.elimMin : s.dmin;
            const hi = mode[k] === 'elim' ? s.elimMax : s.dmax;
            for (const [a, b] of s.pairs) {
                const d = distance(a, b);
                if (d >= lo && d <= hi) return true;
            }
            return false;
        }

        // ---- leaf completion (make_bond), iterative so that one generator frame suffices
        const seenLeaves = new Set();
        const seenBranches = new Set();
        const MEMO_LIMIT = 1500000;
        let interpretTick = 0;
        /** The lower triangle as a compact string (16 cells per character), used as a memo key. */
        function packedMatrix() {
            let out = '', word = 0, bit = 0;
            for (let i = 1; i < N; i++) {
                const row = i * N;
                for (let j = 0; j < i; j++) {
                    if (bond[row + j]) word |= (1 << bit);
                    if (++bit === 16) { out += String.fromCharCode(word); word = 0; bit = 0; }
                }
            }
            return bit ? out + String.fromCharCode(word) : out;
        }
        const seenSolutions = new Set();
        function matrixKey() {
            let s = '';
            for (let i = 1; i < N; i++) for (let j = 0; j < i; j++) s += bond[at(i, j)] ? '1' : '0';
            return s;
        }

        function piOk(a) {
            if (!piNeed[a]) return true;
            let cap = 0;
            const row = a * N;
            for (let v = 0; v < N; v++) if (bond[row + v] && piNeed[v]) cap += Math.min(piNeed[v], 2);
            return cap >= piNeed[a];
        }

        function atomDoneOk(a) {
            if (sum[a] !== sigma[a]) return REASONS.capacity;
            if (propsByAtom[a].length && !propFinalOk(a)) return REASONS.prop;
            if (!piOk(a)) return REASONS.pi;
            return null;
        }

        function connected() {
            if (N <= 1) return true;
            distBuf.fill(-1);
            distBuf[0] = 0;
            let head = 0, tail = 0, seen = 1;
            queue[tail++] = 0;
            while (head < tail) {
                const u = queue[head++];
                const row = u * N;
                for (let v = 0; v < N; v++) if (bond[row + v] && distBuf[v] < 0) { distBuf[v] = 0; queue[tail++] = v; seen++; }
            }
            return seen === N;
        }

        function smallestRing() {
            // girth by BFS from every atom
            let best = Infinity;
            const dist = new Int16Array(N);
            const par = new Int16Array(N);
            for (let s = 0; s < N; s++) {
                dist.fill(-1);
                dist[s] = 0; par[s] = -1;
                let head = 0, tail = 0;
                queue[tail++] = s;
                while (head < tail) {
                    const u = queue[head++];
                    for (let v = 0; v < N; v++) {
                        if (!bond[at(u, v)]) continue;
                        if (dist[v] < 0) { dist[v] = dist[u] + 1; par[v] = u; queue[tail++] = v; }
                        else if (par[u] !== v) best = Math.min(best, dist[u] + dist[v] + 1);
                    }
                }
            }
            return best;
        }

        // pi bond distribution
        function* distributePi(onSolution) {
            const need = Int8Array.from(piNeed);
            const order = new Uint8Array(N * N);
            for (let i = 0; i < N; i++) for (let j = 0; j < N; j++) if (bond[at(i, j)]) order[at(i, j)] = 1;
            let found = 0;
            const stop = { now: false };
            function* rec(u0, start) {
                if (stop.now) return;
                let u = u0;
                if (u < 0 || need[u] === 0) {
                    u = -1;
                    for (let x = 0; x < N; x++) if (need[x] > 0) { u = x; break; }
                    start = 0;
                }
                if (u < 0) { found++; yield* onSolution(order, stop); return; }
                for (let v = start; v < N; v++) {
                    if (v === u || !bond[at(u, v)] || need[v] <= 0 || order[at(u, v)] >= 3) continue;
                    order[at(u, v)]++; order[at(v, u)]++; need[u]--; need[v]--;
                    yield* rec(u, v);
                    order[at(u, v)]--; order[at(v, u)]--; need[u]++; need[v]++;
                }
            }
            yield* rec(-1, 0);
            return found;
        }

        /**
         * Bredt's rule as implemented in LSD (doubles.c, antibredt/abredt): a double bond b=c,
         * where c has at least three neighbours, is forbidden when two further neighbours of c
         * can be reached from a neighbour of b within four bonds without passing b or c,
         * i.e. when b=c lies in two rings of at most seven atoms.
         */
        function antiBredt(order) {
            const nb = (x) => { const r = []; for (let v = 0; v < N; v++) if (order[at(x, v)]) r.push(v); return r; };
            const lan = new Uint8Array(N), lne = new Uint8Array(N), lfu = new Uint8Array(N);
            function abredt(a, b, c, d, e) {
                lan.fill(0); lne.fill(0);
                lan[a] = lne[a] = 1;
                for (let step = 0; step < 4; step++) {
                    lfu.fill(0);
                    let cf = 0;
                    for (let x = 0; x < N; x++) {
                        if (!lne[x]) continue;
                        for (let y = 0; y < N; y++) {
                            if (!order[at(x, y)] || y === b || y === c || lan[y]) continue;
                            lfu[y] = lan[y] = 1;
                            cf++;
                        }
                    }
                    if (!cf) break;
                    lne.set(lfu);
                }
                return lan[d] && lan[e];
            }
            for (let b = 0; b < N; b++) {
                const nbB = nb(b);
                if (nbB.length < 2) continue;
                for (const c of nbB) {
                    if (order[at(b, c)] !== 2) continue;
                    const nbC = nb(c);
                    if (nbC.length < 3) continue;
                    const as = nbB.filter(a => a !== c && nb(a).length > 1);
                    const ds = nbC.filter(d => d !== b && nb(d).length > 1);
                    if (!as.length || ds.length < 2) continue;
                    for (const a of as) {
                        for (let i1 = 1; i1 < ds.length; i1++) {
                            for (let i2 = 0; i2 < i1; i2++) {
                                if (abredt(a, b, c, ds[i1], ds[i2])) return true;
                            }
                        }
                    }
                }
            }
            return false;
        }

        function makeSolution(order) {
            const bonds = [];
            for (let i = 0; i < N; i++) for (let j = i + 1; j < N; j++) if (order[at(i, j)]) bonds.push([i, j, order[at(i, j)]]);
            const key = bonds.map(b => `${b[0]}-${b[1]}-${b[2]}`).join(',');
            return { bonds, key };
        }

        function* finish() {
            state.phase = 'finish';
            counters.completed++;
            const fail = (reason) => { counters.rejectedComplete++; count(reason); return reason; };
            let reason = null;
            if (!connected()) reason = fail(REASONS.disconnected);
            if (!reason) {
                for (let k = 0; k < P.signals.length; k++) if (!signalOk(k)) { reason = fail(REASONS.signal); break; }
            }
            if (!reason && P.minRing > 3 && smallestRing() < P.minRing) reason = fail(REASONS.ring);
            if (reason) {
                if (opts.trace) yield { type: 'reject', reason };
                return;
            }
            let any = false;
            let bredtRejected = 0;
            const it = distributePi(function* (order, stop) {
                if (P.bredt && antiBredt(order)) {
                    bredtRejected++;
                    if (opts.trace) yield { type: 'reject', reason: REASONS.bredt };
                    return;
                }
                any = true;
                if (!opts.allPiVariants) stop.now = true;
                const sol = makeSolution(order);
                if (opts.dedupLabelled && seenSolutions.has(sol.key)) {
                    counters.duplicateSolutions++;
                    if (opts.trace) yield { type: 'duplicate', key: sol.key };
                    return;
                }
                seenSolutions.add(sol.key);
                counters.solutions++;
                sol.smiles = toSmiles(A, sol.bonds);
                sol.index = counters.solutions;
                sol.choices = state.choices.map(c => ({ k: c.k, d: c.option.d, path: c.option.path, elim: !!c.option.elim, satisfied: !!c.satisfied }));
                yield { type: 'solution', solution: sol };
            });
            yield* it;
            if (!any) {
                counters.rejectedComplete++;
                const r = bredtRejected ? REASONS.bredt : REASONS.noPi;
                count(r);
                if (opts.trace && !bredtRejected) yield { type: 'reject', reason: r };
            }
        }

        function* complete() {
            state.phase = 'complete';
            counters.leaves++;
            if (opts.memoLeaves) {
                const key = matrixKey();
                if (seenLeaves.has(key)) {
                    counters.repeatedLeaves++;
                    if (opts.trace) yield { type: 'leaf', repeated: true };
                    return;
                }
                seenLeaves.add(key);
            }
            if (opts.trace) yield { type: 'leaf', repeated: false };

            // free cells in LUCY order: lower triangle, column by column
            const cells = [];
            for (let j = 0; j < N - 1; j++) for (let i = j + 1; i < N; i++) if (!bond[at(i, j)]) cells.push([i, j]);
            const nc = cells.length;
            // rem[ci][a] = number of free cells after position ci that involve atom a
            const rem = new Int16Array((nc + 1) * N);
            for (let ci = nc - 1; ci >= 0; ci--) {
                for (let a = 0; a < N; a++) rem[ci * N + a] = rem[(ci + 1) * N + a];
                if (ci + 1 < nc) {
                    const [i2, j2] = cells[ci + 1];
                    rem[ci * N + i2]++; rem[ci * N + j2]++;
                }
            }
            // atoms completed after cell ci (their last free cell); atoms without free cells: now
            const lastCell = new Int16Array(N).fill(-1);
            cells.forEach(([i, j], ci) => { lastCell[i] = ci; lastCell[j] = ci; });
            const doneAfter = Array.from({ length: nc }, () => []);
            for (let a = 0; a < N; a++) {
                if (lastCell[a] < 0) {
                    const r = atomDoneOk(a);
                    if (r) {
                        counters.prunedNodes++;
                        count(r);
                        if (opts.trace) yield { type: 'cell', cell: null, atom: a, ok: false, reason: r };
                        return;
                    }
                } else doneAfter[lastCell[a]].push(a);
            }
            // needs of atoms before the first free cell must also be reachable
            for (let a = 0; a < N; a++) {
                const total = cells.reduce((s, [i, j]) => s + (i === a || j === a ? 1 : 0), 0);
                if (sigma[a] - sum[a] > total) {
                    counters.prunedNodes++;
                    count(REASONS.capacity);
                    if (opts.trace) yield { type: 'cell', cell: null, atom: a, ok: false, reason: REASONS.capacity };
                    return;
                }
            }
            if (nc === 0) { yield* finish(); return; }

            const val = new Int8Array(nc).fill(-1);
            const isSet = new Uint8Array(nc);
            let ci = 0;
            let tick = 0;
            while (ci >= 0) {
                if (ci === nc) {
                    yield* finish();
                    if (counters.solutions >= opts.maxSolutions) { state.stoppedEarly = true; return; }
                    ci--;
                    continue;
                }
                const [i, j] = cells[ci];
                if (isSet[ci]) { unsetBond(i, j); isSet[ci] = 0; }
                const v = val[ci] === -1 ? 1 : val[ci] === 1 ? 0 : 2;   // try bond first, then no bond
                if (v === 2) { val[ci] = -1; ci--; continue; }
                val[ci] = v;
                counters.nodes++;
                state.cell = [i, j];
                if (!opts.trace && ++tick >= opts.progressEvery) { tick = 0; yield { type: 'progress', counters }; }
                let reason = null;
                if (v === 1) {
                    const pr = tryBond(i, j, ORIGIN.GEN);
                    if (pr) reason = pr.reason; else isSet[ci] = 1;
                }
                if (!reason) {
                    // capacity: can i and j still reach their valence with the cells that remain?
                    if (sigma[i] - sum[i] > rem[ci * N + i] || sigma[j] - sum[j] > rem[ci * N + j]) reason = REASONS.capacity;
                }
                if (!reason) {
                    for (const a of doneAfter[ci]) { const r = atomDoneOk(a); if (r) { reason = r; break; } }
                }
                if (opts.trace) yield { type: 'cell', cell: [i, j], value: v, ok: !reason, reason };
                if (reason) {
                    counters.prunedNodes++;
                    count(reason);
                    continue;   // next value of the same cell
                }
                ci++;
            }
            state.cell = null;
        }

        // ---- interpretation of the correlation signals (analyse_coloc)
        function* interpret(k, elimLeft) {
            if (counters.solutions >= opts.maxSolutions) return;
            if (k === P.signals.length) {
                state.signalIndex = k;
                yield* complete();
                state.phase = 'interpret';
                return;
            }
            state.phase = 'interpret';
            state.signalIndex = k;
            const s = P.signals[k];
            if (opts.memoLeaves && seenBranches.size < MEMO_LIMIT) {
                // the subtree below signal k depends only on the bonds set so far (and on ELIM choices)
                let key = k + '|' + packedMatrix();
                if (P.elim.budget > 0) key += '|' + mode.slice(0, k).map(m => (m === 'elim' ? 1 : 0)).join('');
                if (seenBranches.has(key)) {
                    counters.repeatedBranches++;
                    if (opts.trace) yield { type: 'repeat', k };
                    return;
                }
                seenBranches.add(key);
            }
            if (opts.trace) yield { type: 'enter', k };
            else if (++interpretTick >= opts.progressEvery) { interpretTick = 0; yield { type: 'progress', counters }; }
            // impossible already? distances can only shrink when bonds are added
            if (s.dmin > 1 && !s.eliminable) {
                let possible = false;
                for (const [a, b] of s.pairs) if (distance(a, b) >= s.dmin) { possible = true; break; }
                if (!possible) {
                    counters.rejectedInterpretations++;
                    count(REASONS.tooClose);
                    if (opts.trace) yield { type: 'interpret', k, option: null, ok: false, reason: REASONS.tooClose };
                    return;
                }
            }
            if (opts.skipSatisfied) {
                let sat = false;
                for (const [a, b] of s.pairs) {
                    const d = distance(a, b, s.dmax);
                    if (d >= s.dmin && d <= s.dmax) { sat = true; break; }
                }
                if (sat) {
                    counters.satisfiedSignals++;
                    const choice = { k, option: { d: 0, path: null }, ok: true, satisfied: true };
                    state.choices.push(choice);
                    mode[k] = 'normal';
                    if (opts.trace) yield { type: 'interpret', k, option: choice.option, ok: true, satisfied: true };
                    yield* interpret(k + 1, elimLeft);
                    state.choices.pop();
                    return;
                }
            }
            let options = optionsOf(s, elimLeft);
            if (opts.precheckSaturated) {
                const kept = options.filter(endpointsFree);
                const excluded = options.filter(o => !endpointsFree(o));
                if (excluded.length) {
                    counters.skippedSaturated += excluded.length;
                    const saturatedAtoms = [];
                    for (const [a, b] of s.pairs) for (const x of [a, b]) if (sum[x] >= sigma[x] && !saturatedAtoms.includes(x)) saturatedAtoms.push(x);
                    const remaining = kept.filter(o => o.path).length;
                    if (!remaining && !kept.length) {
                        counters.rejectedInterpretations++;
                        count(REASONS.saturated);
                    }
                    if (opts.trace) yield { type: 'saturated', k, excluded, remaining, atoms: saturatedAtoms, dead: !kept.length };
                    if (!kept.length) return;
                }
                options = kept;
            }
            for (const option of options) {
                counters.interpretations++;
                const added = [];
                let problem = null;
                if (option.path) {
                    for (let p = 0; p + 1 < option.path.length; p++) {
                        const u = option.path[p], v = option.path[p + 1];
                        if (bond[at(u, v)]) continue;
                        const pr = tryBond(u, v, ORIGIN.HMBC);
                        if (pr) { problem = pr; break; }
                        added.push([u, v]);
                    }
                }
                const choice = { k, option, ok: !problem, reason: problem ? problem.reason : null, atom: problem ? problem.atom : null };
                state.choices.push(choice);
                if (problem) {
                    counters.rejectedInterpretations++;
                    count(problem.reason);
                    if (opts.trace) yield { type: 'interpret', k, option, ok: false, reason: problem.reason, atom: problem.atom, other: problem.other, size: problem.size };
                } else {
                    mode[k] = option.elim ? 'elim' : 'normal';
                    if (opts.trace) yield { type: 'interpret', k, option, ok: true };
                    yield* interpret(k + 1, option.elim ? elimLeft - 1 : elimLeft);
                    state.phase = 'interpret';
                    state.signalIndex = k;
                }
                state.choices.pop();
                for (let p = added.length - 1; p >= 0; p--) unsetBond(added[p][0], added[p][1]);
                if (counters.solutions >= opts.maxSolutions) return;
            }
            mode[k] = 'normal';
        }

        function sameOption(a, b) {
            if (a.path && b.path) return a.path.join('-') === b.path.join('-');
            return !a.path && !b.path && !!a.elim === !!b.elim && !!a.later === !!b.later;
        }

        // ---- dynamic order: always interpret the signal with the fewest possible interpretations next
        const doneSig = new Uint8Array(P.signals.length);

        /** Interpretations of signal k that fit the present matrix; [] means the branch is dead. */
        function feasible(k, elimLeft) {
            const s = P.signals[k];
            if (s.dmin > 1 && !s.eliminable) {
                let possible = false;
                for (const [a, b] of s.pairs) if (distance(a, b) >= s.dmin) { possible = true; break; }
                if (!possible) return [];
            }
            if (opts.skipSatisfied) {
                for (const [a, b] of s.pairs) {
                    const d = distance(a, b, s.dmax);
                    if (d >= s.dmin && d <= s.dmax) return [{ d: 0, path: null, satisfied: true }];
                }
            }
            const out = [];
            for (const o of optionsOf(s, elimLeft)) {
                if (opts.precheckSaturated && !endpointsFree(o)) continue;
                if (!o.path) { out.push(o); continue; }
                const added = [];
                let ok = true;
                for (let p = 0; p + 1 < o.path.length; p++) {
                    const u = o.path[p], v = o.path[p + 1];
                    if (bond[at(u, v)]) continue;
                    if (tryBond(u, v, ORIGIN.HMBC)) { ok = false; break; }
                    added.push([u, v]);
                }
                for (let q = added.length - 1; q >= 0; q--) unsetBond(added[q][0], added[q][1]);
                if (ok) out.push(o);
            }
            return out;
        }

        function* interpretDynamic(depth, elimLeft) {
            if (counters.solutions >= opts.maxSolutions) return;
            if (!opts.trace && ++interpretTick >= opts.progressEvery) { interpretTick = 0; yield { type: 'progress', counters }; }
            state.phase = 'interpret';
            if (depth === P.signals.length) {
                state.signalIndex = P.signals.length;
                yield* complete();
                state.phase = 'interpret';
                return;
            }
            if (opts.memoLeaves && seenBranches.size < MEMO_LIMIT) {
                let key = 'd|' + packedMatrix();
                if (P.elim.budget > 0) key += '|' + Array.from(doneSig).join('') + mode.map(m => (m === 'elim' ? 1 : 0)).join('');
                else key += '|' + Array.from(doneSig).join('');
                if (seenBranches.has(key)) {
                    counters.repeatedBranches++;
                    if (opts.trace) yield { type: 'repeat', k: -1 };
                    return;
                }
                seenBranches.add(key);
            }
            let best = -1, bestOpts = null;
            for (let k = 0; k < P.signals.length; k++) {
                if (doneSig[k]) continue;
                const f = feasible(k, elimLeft);
                if (!f.length) {
                    // forward check: this signal can no longer be interpreted, the branch is dead
                    counters.rejectedInterpretations++;
                    count(REASONS.deadSignal);
                    if (opts.trace) {
                        state.signalIndex = k;
                        yield { type: 'deadEnd', k };
                    }
                    return;
                }
                if (!bestOpts || f.length < bestOpts.length) { best = k; bestOpts = f; if (f.length === 1) break; }
            }
            doneSig[best] = 1;
            state.signalIndex = best;
            if (opts.trace) {
                const all = optionsOf(P.signals[best], elimLeft);
                yield { type: 'choose', k: best, feasible: bestOpts, total: all.length, excluded: all.filter(o => !bestOpts.some(b => sameOption(b, o))) };
            }
            for (const option of bestOpts) {
                counters.interpretations++;
                if (option.satisfied) counters.satisfiedSignals++;
                const added = [];
                let problem = null;
                if (option.path) {
                    for (let p = 0; p + 1 < option.path.length; p++) {
                        const u = option.path[p], v = option.path[p + 1];
                        if (bond[at(u, v)]) continue;
                        const pr = tryBond(u, v, ORIGIN.HMBC);
                        if (pr) { problem = pr; break; }
                        added.push([u, v]);
                    }
                }
                if (!problem) {
                    mode[best] = option.elim ? 'elim' : 'normal';
                    state.choices.push({ k: best, option, ok: true, satisfied: !!option.satisfied });
                    if (opts.trace) yield { type: 'interpret', k: best, option, ok: true, satisfied: !!option.satisfied };
                    yield* interpretDynamic(depth + 1, option.elim ? elimLeft - 1 : elimLeft);
                    state.phase = 'interpret';
                    state.signalIndex = best;
                    state.choices.pop();
                }
                for (let q = added.length - 1; q >= 0; q--) unsetBond(added[q][0], added[q][1]);
                if (counters.solutions >= opts.maxSolutions) break;
            }
            mode[best] = 'normal';
            doneSig[best] = 0;
        }

        function* main() {
            yield { type: 'start', counters };
            if (presetProblem) {
                count(presetProblem.reason);
                yield { type: 'presetFailed', problem: presetProblem };
            } else if (N === 1) {
                // a single heavy atom: nothing to connect
                yield* finish();
            } else {
                if (opts.order === 'dynamic') yield* interpretDynamic(0, P.elim.budget);
                else yield* interpret(0, P.elim.budget);
            }
            state.phase = 'done';
            state.finished = true;
            state.cell = null;
            yield { type: 'done', counters };
        }

        return { state, iterator: main(), problem: P, reasons: REASONS, optionsOf: (k) => optionsOf(P.signals[k], P.elim.budget) };
    }

    /** Run to the end and collect all solutions (Node tests, worker). */
    function solveAll(P, options) {
        const run = createRun(P, Object.assign({ trace: false }, options || {}));
        const solutions = [];
        for (const ev of run.iterator) if (ev.type === 'solution') solutions.push(ev.solution);
        return { solutions, counters: run.state.counters, stoppedEarly: run.state.stoppedEarly };
    }

    // ------------------------------------------------------------------ SMILES

    const ORGANIC = { B: [3], C: [4], N: [3, 5], O: [2], P: [3, 5], S: [2, 4, 6], F: [1], Cl: [1], Br: [1], I: [1] };

    function atomSmiles(a, bondSum) {
        const sym = a.sym;
        const charge = a.charge || 0;
        if (!charge && ORGANIC[sym]) {
            const v = ORGANIC[sym].find(x => x >= bondSum);
            if (v !== undefined && v - bondSum === a.h) return sym;
        }
        let s = '[' + sym;
        if (a.h) s += 'H' + (a.h > 1 ? a.h : '');
        if (charge) s += (charge > 0 ? '+' : '-') + (Math.abs(charge) > 1 ? Math.abs(charge) : '');
        return s + ']';
    }

    /** SMILES of a structure given as atoms [{sym, h, charge}] and bonds [[i, j, order]]. Not canonical. */
    function toSmiles(atoms, bonds) {
        return toSmilesOrdered(atoms, bonds).smiles;
    }

    /** Like toSmiles, but also returns the atom indices in the order they appear in the SMILES. */
    function toSmilesOrdered(atoms, bonds) {
        const n = atoms.length;
        const adj = Array.from({ length: n }, () => []);
        const bsum = new Int16Array(n);
        for (const [i, j, o] of bonds) {
            adj[i].push([j, o]); adj[j].push([i, o]);
            bsum[i] += o; bsum[j] += o;
        }
        adj.forEach(l => l.sort((x, y) => x[0] - y[0]));
        const bondSym = o => (o === 2 ? '=' : o === 3 ? '#' : '');
        const visited = new Uint8Array(n);
        const parent = new Int16Array(n).fill(-1);
        const children = Array.from({ length: n }, () => []);
        const ringEdges = Array.from({ length: n }, () => []);
        const ringSeen = new Set();
        function dfs1(u) {
            visited[u] = 1;
            for (const [v, o] of adj[u]) {
                if (v === parent[u]) continue;
                if (!visited[v]) { parent[v] = u; children[u].push([v, o]); dfs1(v); }
                else {
                    const k = u < v ? `${u}-${v}` : `${v}-${u}`;
                    if (!ringSeen.has(k)) { ringSeen.add(k); ringEdges[u].push([v, o]); ringEdges[v].push([u, o]); }
                }
            }
        }
        const emitted = new Uint8Array(n);
        const order = [];
        const openDigit = new Map();
        const free = [];
        let nextDigit = 1;
        const digitStr = d => (d < 10 ? String(d) : '%' + d);
        function emit(u) {
            emitted[u] = 1;
            order.push(u);
            let s = atomSmiles(atoms[u], bsum[u]);
            for (const [v, o] of ringEdges[u]) {
                const k = u < v ? `${u}-${v}` : `${v}-${u}`;
                if (emitted[v] && openDigit.has(k)) {
                    const d = openDigit.get(k);
                    openDigit.delete(k);
                    s += digitStr(d);
                    free.push(d);
                    free.sort((a, b) => a - b);
                } else if (!emitted[v]) {
                    const d = free.length ? free.shift() : nextDigit++;
                    openDigit.set(k, d);
                    s += bondSym(o) + digitStr(d);
                }
            }
            const ch = children[u];
            ch.forEach(([v, o], idx) => {
                const part = bondSym(o) + emit(v);
                s += idx < ch.length - 1 ? '(' + part + ')' : part;
            });
            return s;
        }
        const parts = [];
        for (let s0 = 0; s0 < n; s0++) {
            if (visited[s0]) continue;
            dfs1(s0);
            parts.push(emit(s0));
        }
        return { smiles: parts.join('.'), order };
    }

    return {
        ELEMENTS, REASONS, ORIGIN,
        parseLSD, writeLSD, emptyDataset, datasetFromFormula, parseFormula,
        buildProblem, createRun, solveAll, toSmiles, toSmilesOrdered, formulaOf, dbe, lookupElement, MESSAGES
    };
});
