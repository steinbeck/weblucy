/**
 * WebLucy: the LUCY view. Data input in LSD form (atoms, HSQC, HMBC, COSY, bonds, options),
 * step-by-step run with the interpretation tree and the bond matrix, and the solution gallery.
 */
(function (root) {
    'use strict';
    const L = root.LucyCore;
    const I18N = root.I18N;
    const T = (k, p) => I18N.t(k, p);

    I18N.add({
        'lucy.example': ['Beispiel', 'Example'],
        'lucy.chooseExample': ['Beispiel wählen …', 'Choose an example …'],
        'lucy.groupLecture': ['Vorlesung', 'Lecture'],
        'lucy.groupThesis': ['Doktorarbeit 1995 (LUCY-Testdaten)', 'Thesis 1995 (LUCY test data)'],
        'lucy.newFromFormula': ['Neu aus Summenformel', 'New from formula'],
        'lucy.formulaPlaceholder': ['z. B. C10H16', 'e.g. C10H16'],
        'lucy.openFile': ['LSD-Datei öffnen', 'Open LSD file'],
        'lucy.saveFile': ['LSD speichern', 'Save LSD'],
        'lucy.formula': ['Summenformel', 'Formula'],
        'lucy.dbe': ['DBE', 'DBE'],
        'lucy.atoms': ['Atome', 'Atoms'],
        'lucy.hsqc': ['HSQC', 'HSQC'],
        'lucy.hmbc': ['HMBC', 'HMBC'],
        'lucy.cosy': ['COSY', 'COSY'],
        'lucy.bonds': ['Bindungen', 'Bonds'],
        'lucy.options': ['Optionen', 'Options'],
        'lucy.lsd': ['LSD-Text', 'LSD text'],
        'lucy.data': ['Daten', 'Data'],
        'lucy.run': ['Lauf', 'Run'],
        'lucy.noData': ['Wählen Sie ein Beispiel, öffnen Sie eine LSD-Datei oder legen Sie einen Datensatz aus einer Summenformel an.',
            'Choose an example, open an LSD file or create a dataset from a molecular formula.'],
        'lucy.loading': ['Lade {name} …', 'Loading {name} …'],
        'lucy.loadFailed': ['{name} ließ sich nicht laden. Die Beispiele brauchen einen Webserver (GitHub Pages oder „python3 -m http.server“).',
            'Could not load {name}. The examples need a web server (GitHub Pages or "python3 -m http.server").'],

        // atom table
        'atoms.hint': ['Element, Hybridisierung und Zahl der H je Schweratom (LSD: MULT). δC aus dem ¹³C-Spektrum (SHIX).',
            'Element, hybridisation and number of H per heavy atom (LSD: MULT). δC from the ¹³C spectrum (SHIX).'],
        'atoms.no': ['Nr', 'No'],
        'atoms.el': ['Element', 'Element'],
        'atoms.hyb': ['Hybr.', 'Hybr.'],
        'atoms.h': ['H', 'H'],
        'atoms.shift': ['δC', 'δC'],
        'atoms.hetero': ['an Heteroatom', 'at heteroatom'],
        'atoms.comment': ['Bemerkung', 'Note'],
        'atoms.yes': ['ja', 'yes'],
        'atoms.noV': ['nein', 'no'],
        'atoms.unknown': ['?', '?'],
        'atoms.hsum': ['Summe der H: {sum} von {target}', 'Sum of H: {sum} of {target}'],
        'atoms.hsumFree': ['Summe der H: {sum}', 'Sum of H: {sum}'],
        'atoms.hsumFix': ['bitte die H-Zahlen in der Atomtabelle eintragen (aus DEPT/HSQC).', 'please enter the H counts in the atom table (from DEPT/HSQC).'],
        'atoms.addAtom': ['Atom anhängen', 'Append atom'],
        'atoms.removeAtom': ['Letztes Atom entfernen', 'Remove last atom'],
        'atoms.removeBlocked': ['Das letzte Atom kommt noch in Korrelationen oder Bindungen vor.', 'The last atom is still used in correlations or bonds.'],

        // hsqc
        'hsqc.hint': ['Welches H an welchem Atom sitzt (LSD: HSQC c h). Die H tragen hier dieselbe Nummer wie ihr Atom.',
            'Which H sits on which atom (LSD: HSQC c h). The H carry the number of their atom.'],
        'hsqc.atom': ['Atom', 'Atom'],
        'hsqc.hno': ['H-Nr', 'H no'],
        'hsqc.shiftH': ['δH', 'δH'],
        'hsqc.fill': ['Fehlende HSQC-Zeilen ergänzen', 'Add missing HSQC lines'],
        'hsqc.missing': ['fehlt', 'missing'],

        // grids
        'hmbc.hint': ['Klicken Sie ein Kreuzsignal an: Atom (Spalte) liegt zwei oder drei Bindungen von H (Zeile) entfernt (LSD: HMBC c h).',
            'Click a cross peak: the atom (column) is two or three bonds away from the H (row) (LSD: HMBC c h).'],
        'cosy.hint': ['H–C–C–H: Die beiden Atome, die diese H tragen, sind direkt verbunden (LSD: COSY h1 h2).',
            'H–C–C–H: the two atoms carrying these H are bonded directly (LSD: COSY h1 h2).'],
        'bonds.hint': ['Bindungen, die Sie schon kennen (LSD: BOND a b). Sie stehen fest, bevor gesucht wird.',
            'Bonds you already know (LSD: BOND a b). They are fixed before the search.'],
        'grid.noH': ['Noch keine H mit HSQC-Zeile.', 'No H with an HSQC line yet.'],
        'grid.special': ['Sonderformen, nur im LSD-Text bearbeitbar:', 'Special forms, editable in the LSD text only:'],
        'grid.rowH': ['H an {c}', 'H on {c}'],

        // options
        'opt.minRing': ['Kleinste erlaubte Ringgröße', 'Smallest allowed ring'],
        'opt.minRingHint': ['LUCY-Option; in LSD als Ringfilter (DEFF/FEXP) geschrieben.', 'LUCY option; written to LSD as ring filters (DEFF/FEXP).'],
        'opt.any': ['keine Einschränkung', 'no restriction'],
        'opt.noHH': ['Keine Bindungen zwischen Heteroatomen', 'No bonds between heteroatoms'],
        'opt.noHHHint': ['LUCY-Option; in LSD als HETE-Liste mit PROP … 0 … - geschrieben. Vorsicht bei Peroxiden (Artemisinin!).',
            'LUCY option; written to LSD as a HETE list with PROP … 0 … -. Beware of peroxides (artemisinin!).'],
        'opt.bredt': ['Bredt-Regel: keine Doppelbindung am Brückenkopf kleiner Bicyclen', "Bredt's rule: no double bond at the bridgehead of small bicyclics"],
        'opt.bredtHint': ['Wie LSD (BRUL 1, Voreinstellung). LUCY 1995 kannte die Regel nicht.', 'As LSD (BRUL 1, default). LUCY 1995 did not know this rule.'],
        'opt.elim': ['Bis zu {n} Korrelationen dürfen über bis zu {b} Bindungen laufen (⁴J)', 'Up to {n} correlations may run through up to {b} bonds (⁴J)'],
        'opt.elimLabel': ['Ausnahmen für lange Kopplungen (ELIM)', 'Exceptions for long-range couplings (ELIM)'],
        'opt.elimHint': ['Gegen die ⁴J-Falle: eine als ²J/³J eingegebene ⁴J-Korrelation schließt sonst die richtige Struktur aus.',
            'Against the ⁴J trap: a ⁴J correlation entered as ²J/³J otherwise excludes the right structure.'],
        'opt.count': ['Anzahl', 'Number'],
        'opt.bondsMax': ['Bindungen höchstens', 'Bonds at most'],
        'opt.search': ['Suche', 'Search'],
        'opt.skipSat': ['Schon erfüllte Signale nicht neu deuten', 'Do not interpret signals that are already satisfied'],
        'opt.skipSatHint': ['Verbesserung gegenüber 1995. Aus: LUCY probiert für jedes Signal alle Deutungen, auch wenn die Atome schon nah genug sind.',
            'Improvement over 1995. Off: LUCY tries all interpretations of every signal, even when the atoms are already close enough.'],
        'opt.memo': ['Gleiche Teilmatrizen nur einmal vervollständigen', 'Complete identical partial matrices only once'],
        'opt.allPi': ['Alle Anordnungen der Doppelbindungen zeigen', 'Show all arrangements of the double bonds'],
        'opt.allPiHint': ['Aus (wie LSD): je Gerüst eine Anordnung. An: auch die zweite Kekulé-Struktur eines Cyclobutadiens und ähnliche Varianten.',
            'Off (as LSD): one arrangement per skeleton. On: also the second Kekulé structure of a cyclobutadiene and similar variants.'],
        'opt.memoHint': ['Verschiedene Deutungswege führen oft zur selben Teilmatrix. Aus: wie 1995.', 'Different interpretation paths often lead to the same partial matrix. Off: as in 1995.'],
        'opt.preprocess': ['Vorschläge aus den Verschiebungen (wie LUCY 1995)', 'Suggestions from the shifts (as LUCY 1995)'],
        'opt.preprocessHint': ['LUCY setzte vor dem Lauf C=O- und Ester-Bindungen und schätzte aus δC, welche C an ein Heteroatom gebunden sind. Prüfen Sie die Vorschläge im Protokoll.',
            'Before a run LUCY set C=O and ester bonds and estimated from δC which carbons are bound to a heteroatom. Check the suggestions in the log.'],
        'opt.preprocessRun': ['Vorschläge übernehmen', 'Apply suggestions'],
        'opt.noShifts': ['Keine δC-Werte (SHIX) vorhanden: Es gibt nichts vorzuschlagen.', 'No δC values (SHIX): nothing to suggest.'],

        // lsd text
        'lsd.hint': ['Die Eingabe für LSD (Nuzillard). Änderungen an Tabellen und Feldern erscheinen hier; Änderungen hier mit „Übernehmen“ einlesen.',
            'The input for LSD (Nuzillard). Edits in tables and grids show up here; read edits made here with "Apply".'],
        'lsd.apply': ['Übernehmen', 'Apply'],
        'lsd.warnings': ['Hinweise beim Einlesen:', 'Notes from reading:'],
        'lsd.line': ['Zeile {n}', 'line {n}'],

        // run
        'run.step': ['Schritt', 'Step'],
        'run.play': ['Abspielen', 'Play'],
        'run.pause': ['Anhalten', 'Pause'],
        'run.next': ['Bis zur nächsten Lösung', 'To the next solution'],
        'run.all': ['Alle Lösungen', 'All solutions'],
        'run.stop': ['Abbrechen', 'Cancel'],
        'run.reset': ['Zurücksetzen', 'Reset'],
        'run.speed': ['Tempo', 'Speed'],
        'run.slow': ['langsam', 'slow'],
        'run.medium': ['mittel', 'medium'],
        'run.fast': ['schnell', 'fast'],
        'run.veryfast': ['sehr schnell', 'very fast'],
        'run.problem': ['Die Daten lassen sich so nicht rechnen:', 'The data cannot be used like this:'],
        'run.ready': ['Bereit. „Schritt“ geht die Suche Ereignis für Ereignis durch, „Alle Lösungen“ rechnet am Stück.',
            'Ready. "Step" walks through the search event by event, "All solutions" computes everything at once.'],
        'run.tree': ['Deutungsbaum: der aktuelle Weg', 'Interpretation tree: the current path'],
        'run.treeHint': ['Jedes Signal wird als ²J (direkte Bindung) oder ³J (ein Atom dazwischen) gedeutet; gestrichene Deutungen sind rot.',
            'Every signal is interpreted as ²J (direct bond) or ³J (one atom in between); rejected interpretations are red.'],
        'run.noSignals': ['Keine HMBC-Signale: Die Tiefensuche füllt die Matrix ohne Vorgaben aus Korrelationen.', 'No HMBC signals: the depth-first search fills the matrix without correlation constraints.'],
        'run.matrix': ['Bindungsmatrix', 'Bond matrix'],
        'run.matrixSolution': ['Bindungsmatrix von Lösung {n}', 'Bond matrix of solution {n}'],
        'run.backToRun': ['zurück zum Lauf', 'back to the run'],
        'run.completion': ['Tiefensuche: freie Zellen der unteren Hälfte, Spalte für Spalte', 'Depth-first search: free cells of the lower half, column by column'],
        'run.interpretations': ['Deutungen probiert', 'interpretations tried'],
        'run.rejected': ['davon gestrichen', 'of these rejected'],
        'run.leaves': ['Teilmatrizen vervollständigt', 'partial matrices completed'],
        'run.nodes': ['Zellen probiert', 'cells tried'],
        'run.complete': ['vollständige Matrizen', 'complete matrices'],
        'run.solutions': ['Lösungen', 'solutions'],
        'run.distinct': ['verschiedene Konstitutionen', 'distinct constitutions'],
        'run.time': ['Zeit', 'time'],
        'run.fastNote': ['Am Stück deutet WebLucy immer zuerst das Signal mit den wenigsten möglichen Deutungen; das spart Zeit, das Ergebnis ist dasselbe.',
            'When computing at once, WebLucy always interprets the signal with the fewest possible interpretations first; this saves time, the result is the same.'],

        // messages
        'msg.start': ['Start: Die festen Bindungen (BOND, COSY) stehen in der Matrix.', 'Start: the fixed bonds (BOND, COSY) are in the matrix.'],
        'msg.enter': ['Signal {k}: {label}. Möglich sind {n} Deutungen.', 'Signal {k}: {label}. {n} interpretations are possible.'],
        'msg.enterHmbc': ['Signal {k}: {label} – Atom {a} liegt zwei oder drei Bindungen von den H an Atom {b} entfernt. {n} Deutungen: ²J (Bindung {a}–{b}) oder ³J über eines der {m} anderen Atome.',
            'Signal {k}: {label} – atom {a} is two or three bonds away from the H on atom {b}. {n} interpretations: ²J (bond {a}–{b}) or ³J via one of the {m} other atoms.'],
        'msg.ok2': ['{label} als {j} gedeutet: Bindung {a}–{b}.', '{label} interpreted as {j}: bond {a}–{b}.'],
        'msg.ok3': ['{label} als {j} gedeutet: {a}–{x}–{b}, Atom {x} liegt dazwischen.', '{label} interpreted as {j}: {a}–{x}–{b}, atom {x} in between.'],
        'msg.ok4': ['{label} als {j} gedeutet: {path}.', '{label} interpreted as {j}: {path}.'],
        'msg.okLater': ['{label}: der lange Weg wird erst am Ende geprüft.', '{label}: the long path is only checked at the end.'],
        'msg.okElim': ['{label}: als Ausnahme behandelt (ELIM), darf über mehr Bindungen laufen.', '{label}: treated as an exception (ELIM), may run through more bonds.'],
        'msg.satisfied': ['{label} ist schon erfüllt: Die Atome sind nah genug, es braucht keine neue Bindung.', '{label} is already satisfied: the atoms are close enough, no new bond is needed.'],
        'msg.rejected': ['{label} als {what} gestrichen: {why}', '{label} as {what} rejected: {why}'],
        'msg.tooClose': ['{label}: Die Atome sind schon näher, als das Signal erlaubt. Zweig gestrichen.', '{label}: the atoms are already closer than the signal allows. Branch rejected.'],
        'msg.leaf': ['Alle Signale gedeutet. Die Tiefensuche füllt jetzt die übrigen Zellen.', 'All signals interpreted. The depth-first search now fills the remaining cells.'],
        'msg.leafRepeated': ['Diese Teilmatrix kam schon einmal vor und wird übersprungen.', 'This partial matrix occurred before and is skipped.'],
        'msg.cell': ['Zelle ({i},{j}) = {v}', 'Cell ({i},{j}) = {v}'],
        'msg.cellRejected': ['Zelle ({i},{j}) = {v} geht nicht: {why}', 'Cell ({i},{j}) = {v} fails: {why}'],
        'msg.atomRejected': ['Gestrichen: {why}', 'Rejected: {why}'],
        'msg.reject': ['Vollständige Matrix verworfen: {why}', 'Complete matrix rejected: {why}'],
        'msg.duplicate': ['Dieselbe Struktur mit derselben Nummerierung gab es schon.', 'The same structure with the same numbering was found before.'],
        'msg.solution': ['Lösung {n} gefunden.', 'Solution {n} found.'],
        'msg.done': ['Fertig: {s} Lösungen, davon {d} verschiedene Konstitutionen.', 'Done: {s} solutions, {d} distinct constitutions.'],
        'msg.doneNone': ['Fertig: keine Lösung. Die Randbedingungen widersprechen sich, oder eine Korrelation ist länger als angenommen (⁴J?).',
            'Done: no solution. The constraints contradict each other, or a correlation is longer than assumed (⁴J?).'],
        'msg.presetFailed': ['Die festen Bindungen passen nicht zusammen ({label}): {why}', 'The fixed bonds do not fit together ({label}): {why}'],
        'msg.cancelled': ['Abgebrochen.', 'Cancelled.'],
        'msg.stoppedEarly': ['Nach {n} Lösungen angehalten ({d} verschiedene). Es fehlen Randbedingungen.', 'Stopped after {n} solutions ({d} distinct). Constraints are missing.'],
        'msg.computing': ['Rechne … {n} Zellen probiert, {s} Lösungen', 'Computing … {n} cells tried, {s} solutions'],

        // reasons
        'why.valence': ['Atom {a} ({type}) bekäme zu viele Bindungen; es kann nur {free} zu anderen Schweratomen eingehen.', 'atom {a} ({type}) would get too many bonds; it can form only {free} to other heavy atoms.'],
        'why.heteroHetero': ['Bindung zwischen zwei Heteroatomen ist verboten.', 'bond between two heteroatoms is forbidden.'],
        'why.ringSize': ['es entstünde ein {size}-Ring, zu klein.', 'a {size}-membered ring would form, too small.'],
        'why.prop': ['Atom {a} verletzt eine Nachbarschaftsbedingung (PROP).', 'atom {a} violates a neighbourhood condition (PROP).'],
        'why.capacity': ['Atom {a} kann seine Bindigkeit nicht mehr erreichen.', 'atom {a} can no longer reach its valence.'],
        'why.pi': ['Atom {a} findet keinen Partner für seine Mehrfachbindung.', 'atom {a} finds no partner for its multiple bond.'],
        'why.disconnected': ['das Molekül zerfällt in Teile.', 'the molecule falls apart.'],
        'why.signal': ['ein Korrelationssignal ist nicht erfüllt.', 'a correlation signal is not satisfied.'],
        'why.noPiAssignment': ['die Doppelbindungen lassen sich nicht verteilen.', 'the double bonds cannot be distributed.'],
        'why.bredt': ['Doppelbindung am Brückenkopf (Bredt-Regel).', 'double bond at a bridgehead (Bredt\'s rule).'],
        'why.tooClose': ['die Atome sind schon zu nah.', 'the atoms are already too close.'],

        // solutions
        'sol.title': ['Lösungen', 'Solutions'],
        'sol.none': ['Noch keine Lösungen.', 'No solutions yet.'],
        'sol.summary': ['{s} Lösungen (Zuordnungen), {d} verschiedene Konstitutionen', '{s} solutions (assignments), {d} distinct constitutions'],
        'sol.onlyDistinct': ['nur verschiedene zeigen', 'show distinct only'],
        'sol.numbers': ['Atomnummern', 'atom numbers'],
        'sol.download': ['SMILES herunterladen', 'Download SMILES'],
        'sol.no': ['Lösung {n}', 'Solution {n}'],
        'sol.times': ['×{k} Zuordnungen', '×{k} assignments'],
        'sol.more': ['Gezeigt werden die ersten {n}.', 'Showing the first {n}.'],
        'sol.rdkitMissing': ['Zeichnung lädt …', 'Loading drawing …'],

        'legend.bond': ['BOND (vorgegeben)', 'BOND (given)'],
        'legend.cosy': ['aus COSY', 'from COSY'],
        'legend.hmbc': ['aus HMBC-Deutung', 'from HMBC interpretation'],
        'legend.gen': ['von der Tiefensuche', 'by the depth-first search'],
        'legend.near': ['oben: Paar muss nah sein (HMBC)', 'upper: pair must be close (HMBC)'],
        'legend.cur': ['aktuelle Zelle', 'current cell']
    });

    // ------------------------------------------------------------------ examples

    const EXAMPLES = [
        { file: 'alpha-pinen.lsd', group: 'lecture', de: 'α-Pinen (C₁₀H₁₆, 17 HMBC) – 2 Lösungen', en: 'α-Pinene (C₁₀H₁₆, 17 HMBC) – 2 solutions' },
        { file: 'alpha-pinen-wenige-hmbc.lsd', group: 'lecture', de: 'α-Pinen mit nur 11 HMBC – 20 Lösungen', en: 'α-Pinene with only 11 HMBC – 20 solutions' },
        { file: 'butan-2-ol.lsd', group: 'lecture', de: 'Butan-2-ol (C₄H₁₀O) – COSY entscheidet', en: 'Butan-2-ol (C₄H₁₀O) – COSY decides' },
        { file: 'essigester.lsd', group: 'lecture', de: 'Essigsäureethylester (C₄H₈O₂)', en: 'Ethyl acetate (C₄H₈O₂)' },
        { file: 'essigester-4j-falle.lsd', group: 'lecture', de: 'Essigester mit ⁴J-Falle – 0 Lösungen', en: 'Ethyl acetate with ⁴J trap – 0 solutions' },
        { file: 'c4h10o-ether.lsd', group: 'lecture', de: 'C₄H₁₀O-Ether: der Duplikatfehler von 1995', en: 'C₄H₁₀O ethers: the duplicate bug of 1995' },
        { file: 'lucy1995-alpha-pinen.lsd', group: 'thesis', de: 'α-Pinen (Daten der Arbeit)', en: 'α-Pinene (thesis data)' },
        { file: 'lucy1995-eupatoriochromen.lsd', group: 'thesis', de: 'Eupatoriochromen (C₁₃H₁₄O₃)', en: 'Eupatoriochromene (C₁₃H₁₄O₃)' },
        { file: 'lucy1995-precocen-ii.lsd', group: 'thesis', de: 'Precocen II (C₁₃H₁₆O₃)', en: 'Precocene II (C₁₃H₁₆O₃)' },
        { file: 'lucy1995-naphthofuran.lsd', group: 'thesis', de: 'Naphthofuran (C₁₅H₁₆O)', en: 'Naphthofuran (C₁₅H₁₆O)' },
        { file: 'lucy1995-maravuviasaeure.lsd', group: 'thesis', de: 'Maravuviasäure (C₂₀H₃₀O₂)', en: 'Maravuvic acid (C₂₀H₃₀O₂)' },
        { file: 'lucy1995-tropanalkaloid.lsd', group: 'thesis', de: 'Tropanalkaloid (C₁₉H₂₇NO₆)', en: 'Tropane alkaloid (C₁₉H₂₇NO₆)' },
        { file: 'lucy1995-sendarwin.lsd', group: 'thesis', de: 'Sendarwin (C₂₁H₂₈O₆)', en: 'Sendarwin (C₂₁H₂₈O₆)' },
        { file: 'lucy1995-acanthifolin.lsd', group: 'thesis', de: 'Acanthifolin (C₁₇H₂₂O₄)', en: 'Acanthifolin (C₁₇H₂₂O₄)' },
        { file: 'lucy1995-eurabidiol.lsd', group: 'thesis', de: 'Eurabidiol (C₁₅H₂₈O₂)', en: 'Eurabidiol (C₁₅H₂₈O₂)' }
    ];

    const MAX_SOLUTIONS = 5000;
    const SUB = { 0: '₀', 1: '₁', 2: '₂', 3: '₃', 4: '₄', 5: '₅', 6: '₆', 7: '₇', 8: '₈', 9: '₉' };
    const subscript = (s) => s.replace(/\d/g, d => SUB[d]);
    const JLABEL = (n) => ({ 2: '²J', 3: '³J', 4: '⁴J', 5: '⁵J' }[n] || `${n}J`);
    const esc = (s) => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));

    // ------------------------------------------------------------------ state

    const S = {
        el: null,
        ds: null,
        name: '',
        targetH: null,
        problem: null,
        problemError: null,
        run: null,
        runKind: null,           // 'trace' | 'fast'
        playing: false,
        timer: null,
        busy: false,
        lastEvent: null,
        message: '',
        messageKind: '',
        altStatus: {},           // signal index -> {optionKey: 'no' | 'yes'}
        solutions: [],
        groups: new Map(),       // canonical smiles -> {first, count}
        selected: null,          // solution index shown in the matrix
        onlyDistinct: true,
        numbers: true,
        dataTab: 'atoms',
        speed: 250,
        skipSatisfied: true,
        memoLeaves: true,
        allPi: false,
        preprocessLog: '',
        startTime: 0,
        elapsed: 0
    };

    // ------------------------------------------------------------------ dataset helpers

    function atomById(id) { return S.ds.atoms.find(a => a.id === id); }
    function atomLabel(id) {
        const a = atomById(id);
        if (!a) return String(id);
        const sym = (L.lookupElement(a.el) || { sym: a.el }).sym;
        return sym === 'C' ? String(id) : `${sym}${id}`;
    }
    function hOwnerMap() {
        const m = new Map();
        S.ds.hsqc.forEach(x => m.set(x.h, x.c));
        return m;
    }
    function hList() {
        // all H numbers defined by HSQC, ordered by their atom
        const seen = new Set();
        return S.ds.hsqc.filter(x => (seen.has(x.h) ? false : seen.add(x.h))).sort((a, b) => a.c - b.c || a.h - b.h);
    }
    const simpleCorr = (x) => x.min === null && x.max === null;
    function findHmbc(c, h) { return S.ds.hmbc.findIndex(x => simpleCorr(x) && x.c.length === 1 && x.h.length === 1 && x.c[0] === c && x.h[0] === h); }
    function findCosy(h1, h2) {
        return S.ds.cosy.findIndex(x => simpleCorr(x) && x.h1.length === 1 && x.h2.length === 1 &&
            ((x.h1[0] === h1 && x.h2[0] === h2) || (x.h1[0] === h2 && x.h2[0] === h1)));
    }
    function findBond(a, b) { return S.ds.bonds.findIndex(x => (x.a === a && x.b === b) || (x.a === b && x.b === a)); }

    function heteListName(create) {
        const l = S.ds.lists.find(x => x.kind === 'HETE');
        if (l) return l.name;
        if (!create) return null;
        let k = 1;
        while (S.ds.lists.some(x => x.name === `L${k}`)) k++;
        S.ds.lists.push({ name: `L${k}`, kind: 'HETE', args: [] });
        return `L${k}`;
    }
    function attachOf(id) {
        const hl = heteListName(false);
        if (!hl) return null;
        for (const p of S.ds.props) {
            if (p.target !== id || p.list !== hl) continue;
            if (p.n >= 1 && (p.sign === '+' || !p.sign)) return 'yes';
            if (p.n === 0 && p.sign === '-') return 'no';
        }
        return null;
    }
    function setAttach(id, val) {
        const hl = heteListName(val !== null);
        if (hl) S.ds.props = S.ds.props.filter(p => !(p.target === id && p.list === hl && ((p.n >= 1 && p.sign !== '-') || (p.n === 0 && p.sign === '-'))));
        if (val === 'yes') S.ds.props.push({ target: id, n: 1, list: hl, sign: '+', comment: T('atoms.hetero') + ': ' + T('atoms.yes') });
        if (val === 'no') S.ds.props.push({ target: id, n: 0, list: hl, sign: '-', comment: T('atoms.hetero') + ': ' + T('atoms.noV') });
        cleanupHete();
    }
    function noHHOn() {
        const hl = heteListName(false);
        return !!hl && S.ds.props.some(p => p.target === hl && p.list === hl && p.n === 0 && p.sign === '-');
    }
    function setNoHH(on) {
        const hl = heteListName(on);
        if (!hl) return;
        S.ds.props = S.ds.props.filter(p => !(p.target === hl && p.list === hl && p.n === 0 && p.sign === '-'));
        if (on) S.ds.props.push({ target: hl, n: 0, list: hl, sign: '-', comment: T('opt.noHH') });
        cleanupHete();
    }
    function cleanupHete() {
        const hl = heteListName(false);
        if (hl && !S.ds.props.some(p => p.list === hl || p.target === hl)) S.ds.lists = S.ds.lists.filter(l => l.name !== hl);
    }

    // ------------------------------------------------------------------ problem and run

    function datasetChanged(opts) {
        stopTimers();
        S.run = null;
        S.runKind = null;
        S.solutions = [];
        S.groups = new Map();
        S.selected = null;
        S.altStatus = {};
        S.lastEvent = null;
        S.message = '';
        try {
            const nH = S.ds.atoms.reduce((s, a) => s + a.h, 0);
            if (S.targetH !== null && nH !== S.targetH) throw new Error(T('atoms.hsum', { sum: nH, target: S.targetH }) + ' – ' + T('atoms.hsumFix'));
            S.problem = L.buildProblem(S.ds);
            S.problemError = null;
        } catch (e) {
            S.problem = null;
            S.problemError = e.message;
        }
        if (!opts || !opts.keepText) S.lsdText = L.writeLSD(S.ds);
        render();
    }

    function newRun(kind) {
        S.run = L.createRun(S.problem, {
            trace: kind === 'trace',
            skipSatisfied: S.skipSatisfied,
            memoLeaves: S.memoLeaves,
            allPiVariants: S.allPi,
            order: kind === 'fast' ? 'dynamic' : 'file',
            progressEvery: 3000,
            maxSolutions: MAX_SOLUTIONS
        });
        S.runKind = kind;
        S.solutions = [];
        S.groups = new Map();
        S.selected = null;
        S.altStatus = {};
        S.startTime = performance.now();
        S.elapsed = 0;
    }

    function stopTimers() {
        if (S.timer) clearTimeout(S.timer);
        S.timer = null;
        S.playing = false;
        S.busy = false;
    }

    function addSolution(sol) {
        sol.canonical = root.Depict && root.Depict.isReady() ? root.Depict.canonical(sol.smiles) : null;
        S.solutions.push(sol);
        const key = sol.canonical || sol.smiles;
        const g = S.groups.get(key);
        if (g) g.count++;
        else S.groups.set(key, { first: sol, count: 1 });
    }

    function regroup() {
        S.groups = new Map();
        for (const sol of S.solutions) {
            if (!sol.canonical && root.Depict.isReady()) sol.canonical = root.Depict.canonical(sol.smiles);
            const key = sol.canonical || sol.smiles;
            const g = S.groups.get(key);
            if (g) g.count++;
            else S.groups.set(key, { first: sol, count: 1 });
        }
    }

    function optionKey(o) {
        if (!o) return 'none';
        if (o.elim) return 'elim';
        if (o.later) return 'later';
        return `${o.d}:${o.path.join('-')}`;
    }

    /** Process one event of the run: update the message and the tree bookkeeping. */
    function handleEvent(ev) {
        S.lastEvent = ev;
        const P = S.problem;
        switch (ev.type) {
            case 'start':
                setMsg(T('msg.start'));
                break;
            case 'enter': {
                for (const k of Object.keys(S.altStatus)) if (+k >= ev.k) delete S.altStatus[k];
                S.altStatus[ev.k] = {};
                const n = S.run.optionsOf(ev.k).length;
                const sg = P.signals[ev.k];
                const plain = sg.kind === 'HMBC' && sg.pairs.length === 1 && sg.dmin === 1 && sg.dmax === 2;
                if (plain) setMsg(T('msg.enterHmbc', { k: ev.k + 1, label: sg.label, n, a: atomLabel(P.atoms[sg.pairs[0][0]].id), b: atomLabel(P.atoms[sg.pairs[0][1]].id), m: P.n - 2 }));
                else setMsg(T('msg.enter', { k: ev.k + 1, label: sg.label, n }));
                break;
            }
            case 'interpret': {
                const s = P.signals[ev.k];
                const st = S.altStatus[ev.k] || (S.altStatus[ev.k] = {});
                if (ev.satisfied) { setMsg(T('msg.satisfied', { label: s.label }), 'ok'); break; }
                if (!ev.option) { setMsg(T('msg.tooClose', { label: s.label }), 'warn'); break; }
                st[optionKey(ev.option)] = ev.ok ? 'yes' : 'no';
                const o = ev.option;
                const lab = (i) => atomLabel(P.atoms[i].id);
                const j = o.d === Infinity ? '' : JLABEL(o.d + s.jOffset);
                if (ev.ok) {
                    if (o.elim) setMsg(T('msg.okElim', { label: s.label }), 'ok');
                    else if (o.later) setMsg(T('msg.okLater', { label: s.label }), 'ok');
                    else if (o.d === 1) setMsg(T('msg.ok2', { label: s.label, j, a: lab(o.path[0]), b: lab(o.path[1]) }), 'ok');
                    else if (o.d === 2) setMsg(T('msg.ok3', { label: s.label, j, a: lab(o.path[0]), x: lab(o.path[1]), b: lab(o.path[2]) }), 'ok');
                    else setMsg(T('msg.ok4', { label: s.label, j, path: o.path.map(lab).join('–') }), 'ok');
                } else {
                    const what = o.d === 1 ? `${j} ${lab(o.path[0])}–${lab(o.path[1])}` : o.path ? `${j} ${o.path.map(lab).join('–')}` : '';
                    setMsg(T('msg.rejected', { label: s.label, what, why: why(ev.reason, ev) }), 'error');
                }
                break;
            }
            case 'leaf':
                setMsg(ev.repeated ? T('msg.leafRepeated') : T('msg.leaf'), ev.repeated ? 'warn' : 'ok');
                break;
            case 'cell':
                if (!ev.cell) setMsg(T('msg.atomRejected', { why: why(ev.reason, ev) }), 'error');
                else {
                    const [i, j] = ev.cell;
                    const params = { i: atomLabel(P.atoms[i].id), j: atomLabel(P.atoms[j].id), v: ev.value };
                    if (ev.ok) setMsg(T('msg.cell', params));
                    else setMsg(T('msg.cellRejected', Object.assign(params, { why: why(ev.reason, { atom: guessAtom(ev) }) })), 'error');
                }
                break;
            case 'reject':
                setMsg(T('msg.reject', { why: why(ev.reason, ev) }), 'error');
                break;
            case 'duplicate':
                setMsg(T('msg.duplicate'), 'warn');
                break;
            case 'solution':
                addSolution(ev.solution);
                setMsg(T('msg.solution', { n: ev.solution.index }), 'ok');
                break;
            case 'presetFailed':
                setMsg(T('msg.presetFailed', { label: ev.problem.label, why: why(ev.problem.reason, ev.problem) }), 'error');
                break;
            case 'done':
                S.elapsed = performance.now() - S.startTime;
                regroup();
                if (S.run.state.stoppedEarly) setMsg(T('msg.stoppedEarly', { n: MAX_SOLUTIONS, d: S.groups.size }), 'warn');
                else if (S.solutions.length) setMsg(T('msg.done', { s: S.solutions.length, d: S.groups.size }), 'ok');
                else setMsg(T('msg.doneNone'), 'warn');
                break;
            default:
                break;
        }
    }

    function guessAtom(ev) {
        // the atom that failed in a cell event: valence/capacity apply to i or j
        if (!ev.cell) return ev.atom;
        const [i, j] = ev.cell;
        const st = S.run.state;
        const sig = (x) => S.problem.atoms[x].sigma;
        if (ev.reason === 'valence') return st.sum[i] + 1 > sig(i) ? i : j;
        if (ev.reason === 'capacity') return (sig(j) - st.sum[j]) > 0 ? j : i;
        return j;
    }

    function atomType(at) {
        const sub = (n) => (n > 1 ? subscript(String(n)) : '');
        let s = at.sym + (at.h ? 'H' + sub(at.h) : '');
        if (at.hyb === 2) s += ', sp²';
        if (at.hyb === 1) s += ', sp';
        return s;
    }

    function why(reason, ev) {
        const P = S.problem;
        const at = ev && ev.atom !== undefined && ev.atom !== null ? P.atoms[ev.atom] : null;
        const a = at ? atomLabel(at.id) : '?';
        return T('why.' + reason, { a, size: ev && ev.size, type: at ? atomType(at) : '', free: at ? at.sigma : '' });
    }

    function setMsg(text, kind) {
        S.message = text;
        S.messageKind = kind || '';
    }

    // stepping
    function stepOnce() {
        if (!S.problem) return false;
        if (!S.run || S.runKind !== 'trace' || S.run.state.finished) newRun('trace');
        const r = S.run.iterator.next();
        if (r.done) return false;
        handleEvent(r.value);
        return r.value.type !== 'done';
    }

    function onStep() {
        stopTimers();
        S.selected = null;
        stepOnce();
        render();
    }

    function onPlay() {
        if (S.playing) { stopTimers(); render(); return; }
        if (!S.problem) return;
        S.playing = true;
        S.selected = null;
        const tick = () => {
            if (!S.playing) return;
            const more = stepOnce();
            render();
            if (!more) { stopTimers(); render(); return; }
            S.timer = setTimeout(tick, S.speed);
        };
        tick();
    }

    /** Advance in time slices until stop(ev) is true or the run ends. */
    function pump(stop, onDone) {
        S.busy = true;
        const slice = () => {
            if (!S.busy) return;
            const t0 = performance.now();
            while (performance.now() - t0 < 30) {
                const r = S.run.iterator.next();
                if (r.done) { S.busy = false; break; }
                handleEvent(r.value);
                if (r.value.type === 'done' || stop(r.value)) { S.busy = false; break; }
            }
            if (S.busy) {
                if (S.runKind === 'fast') setMsg(T('msg.computing', { n: S.run.state.counters.nodes.toLocaleString(), s: S.solutions.length }));
                renderRunLight();
                S.timer = setTimeout(slice, 0);
            } else {
                if (onDone) onDone();
                render();
            }
        };
        slice();
    }

    function onNext() {
        stopTimers();
        if (!S.problem) return;
        if (!S.run || S.runKind !== 'trace' || S.run.state.finished) newRun('trace');
        S.selected = null;
        pump(ev => ev.type === 'solution');
    }

    function onAll() {
        stopTimers();
        if (!S.problem) return;
        newRun('fast');
        render();
        pump(() => false);
    }

    function onCancel() {
        stopTimers();
        setMsg(T('msg.cancelled'), 'warn');
        render();
    }

    function onReset() {
        stopTimers();
        S.run = null;
        S.runKind = null;
        S.solutions = [];
        S.groups = new Map();
        S.selected = null;
        S.altStatus = {};
        S.message = '';
        render();
    }

    // ------------------------------------------------------------------ LUCY 1995 preprocessing

    /**
     * The automatic preprocessing of LUCY 0.7 (COLOCON.BAS: analyse_if_hetero_attached,
     * assign_groups), with the two shift ranges that never fired because of a VB expression
     * bug written as intended.
     */
    function preprocess() {
        const log = [];
        const ds = S.ds;
        const shifts = ds.shix;
        const C = ds.atoms.filter(a => (L.lookupElement(a.el) || {}).sym === 'C');
        const heteros = ds.atoms.filter(a => (L.lookupElement(a.el) || {}).sym !== 'C');
        if (!C.some(a => shifts[a.id] !== undefined)) { S.preprocessLog = T('opt.noShifts'); return; }
        const usedInBond = (id) => ds.bonds.some(b => b.a === id || b.b === id);
        const freeO = (hyb) => heteros.find(a => (L.lookupElement(a.el) || {}).sym === 'O' && a.hyb === hyb && a.h === 0 && !usedInBond(a.id));
        // groups
        for (const a of C) {
            const d = shifts[a.id];
            if (d === undefined || a.h !== 0) continue;
            if (d >= 168 && d <= 180) {
                log.push(`C${a.id}, ${d} ppm, ${I18N.lang === 'de' ? 'quartär: Carbonsäure, Ester oder Anhydrid' : 'quaternary: carboxylic acid, ester or anhydride'}`);
                const o2 = freeO(2);
                if (o2 && findBond(a.id, o2.id) < 0) { ds.bonds.push({ a: a.id, b: o2.id, comment: 'LUCY: C=O' }); log.push(`  BOND ${a.id} ${o2.id} (C=O)`); }
                const o3 = freeO(3);
                if (o3 && findBond(a.id, o3.id) < 0) { ds.bonds.push({ a: a.id, b: o3.id, comment: 'LUCY: -O-' }); log.push(`  BOND ${a.id} ${o3.id} (-O-)`); }
            } else if (d > 180) {
                const o2 = freeO(2);
                log.push(`C${a.id}, ${d} ppm, ${I18N.lang === 'de' ? 'Keton oder Aldehyd' : 'ketone or aldehyde'}`);
                if (o2 && findBond(a.id, o2.id) < 0) { ds.bonds.push({ a: a.id, b: o2.id, comment: 'LUCY: C=O' }); log.push(`  BOND ${a.id} ${o2.id} (C=O)`); }
            }
        }
        // hetero attachment heuristic (only with heteroatoms in the formula)
        if (heteros.length) {
            const ranges = {
                0: { yes: (d) => d > 150 || (d >= 70 && d <= 85), no: (d) => d < 50 },
                1: { yes: (d) => d > 150 || (d >= 60 && d <= 95), no: (d) => d < 40 },
                2: { yes: (d) => (d >= 45 && d <= 70) || (d >= 90 && d <= 110), no: (d) => d < 30 },
                3: { yes: (d) => d >= 45 && d <= 70, no: (d) => d < 30 }
            };
            for (const a of C) {
                const d = shifts[a.id];
                const r = ranges[a.h];
                if (d === undefined || !r || attachOf(a.id)) continue;
                const v = r.yes(d) ? 'yes' : r.no(d) ? 'no' : null;
                if (!v) continue;
                setAttach(a.id, v);
                log.push(`C${a.id}, ${d} ppm, ${['C', 'CH', 'CH2', 'CH3'][a.h]}: ${T('atoms.hetero')} = ${v === 'yes' ? T('atoms.yes') : T('atoms.noV')}`);
            }
        }
        S.preprocessLog = log.length ? log.join('\n') : '—';
        datasetChanged();
    }

    // ------------------------------------------------------------------ rendering

    function render() {
        if (!S.el) return;
        if (!S.ds) {
            S.el.innerHTML = `${datasetBarHtml()}<div class="empty" style="margin-top:14px">${esc(T('lucy.noData'))}</div>`;
            bindDatasetBar();
            return;
        }
        const scrollTops = {};
        S.el.querySelectorAll('[data-keep-scroll]').forEach(e => { scrollTops[e.dataset.keepScroll] = e.scrollTop; });
        S.el.innerHTML = `
            <div class="lucy-top">
                ${datasetBarHtml()}
                ${factsHtml()}
            </div>
            <div class="lucy-grid">
                <div class="panel" id="lucy-data">${dataPanelHtml()}</div>
                <div class="panel" id="lucy-run">${runPanelHtml()}</div>
            </div>
            <div class="panel" id="lucy-solutions" style="margin-top:14px">${solutionsHtml()}</div>`;
        S.el.querySelectorAll('[data-keep-scroll]').forEach(e => { if (scrollTops[e.dataset.keepScroll]) e.scrollTop = scrollTops[e.dataset.keepScroll]; });
        bindDatasetBar();
        bindData();
        bindRun();
        bindSolutions();
        scrollTreeToCurrent();
    }

    function renderRunLight() {
        const runEl = S.el && S.el.querySelector('#lucy-run');
        if (!runEl) return;
        const keep = runEl.querySelector('[data-keep-scroll="tree"]');
        const top = keep ? keep.scrollTop : 0;
        runEl.innerHTML = runPanelHtml();
        const t2 = runEl.querySelector('[data-keep-scroll="tree"]');
        if (t2) t2.scrollTop = top;
        bindRun();
    }

    function datasetBarHtml() {
        const opts = (group) => EXAMPLES.filter(e => e.group === group)
            .map(e => `<option value="${esc(e.file)}" ${S.name === e.file ? 'selected' : ''}>${esc(I18N.lang === 'de' ? e.de : e.en)}</option>`).join('');
        return `
            <div class="dataset-bar">
                <select id="lucy-example" aria-label="${esc(T('lucy.example'))}">
                    <option value="">${esc(T('lucy.chooseExample'))}</option>
                    <optgroup label="${esc(T('lucy.groupLecture'))}">${opts('lecture')}</optgroup>
                    <optgroup label="${esc(T('lucy.groupThesis'))}">${opts('thesis')}</optgroup>
                </select>
                <span class="row">
                    <input type="text" id="lucy-formula" size="10" placeholder="${esc(T('lucy.formulaPlaceholder'))}" aria-label="${esc(T('lucy.formula'))}">
                    <button class="btn small" id="lucy-new">${esc(T('lucy.newFromFormula'))}</button>
                </span>
                <label class="btn small">${esc(T('lucy.openFile'))}<input type="file" id="lucy-file" accept=".lsd,.txt,text/plain" hidden></label>
                <button class="btn small" id="lucy-save" ${S.ds ? '' : 'disabled'}>${esc(T('lucy.saveFile'))}</button>
            </div>`;
    }

    function factsHtml() {
        const P = S.problem;
        const nH = S.ds.atoms.reduce((s, a) => s + a.h, 0);
        let formula = '';
        let dbe = '';
        try {
            const A = S.ds.atoms.map(a => {
                const el = L.lookupElement(a.el) || { sym: a.el, valence: 4 };
                return { sym: el.sym, h: a.h, valence: el.valence + (a.charge || 0) };
            });
            formula = L.formulaOf(A);
            dbe = L.dbe(A);
        } catch (e) { /* incomplete data */ }
        const hNote = S.targetH !== null ? ` <span class="${nH === S.targetH ? 'hint' : ''}" style="${nH === S.targetH ? '' : 'color:var(--red)'}">(${esc(T('atoms.hsum', { sum: nH, target: S.targetH }))})</span>` : '';
        return `
            <div class="facts">
                <span>${esc(T('lucy.formula'))}: <b class="formula">${esc(subscript(formula))}</b>${hNote}</span>
                <span>${esc(T('lucy.dbe'))}: <b>${esc(String(dbe))}</b></span>
                <span>${esc(T('lucy.atoms'))}: <b>${S.ds.atoms.length}</b></span>
                <span>HMBC: <b>${S.ds.hmbc.length}</b></span>
                <span>COSY: <b>${S.ds.cosy.length}</b></span>
                <span>BOND: <b>${S.ds.bonds.length}</b></span>
                ${P ? `<span class="hint">${esc(S.name)}</span>` : ''}
            </div>`;
    }

    // ---- data panel
    function dataPanelHtml() {
        const tabs = [
            ['atoms', T('lucy.atoms'), S.ds.atoms.length],
            ['hsqc', T('lucy.hsqc'), S.ds.hsqc.length],
            ['hmbc', T('lucy.hmbc'), S.ds.hmbc.length],
            ['cosy', T('lucy.cosy'), S.ds.cosy.length],
            ['bonds', T('lucy.bonds'), S.ds.bonds.length],
            ['options', T('lucy.options'), null],
            ['lsd', T('lucy.lsd'), null]
        ];
        const bar = `<div class="subtabs" role="tablist">${tabs.map(([k, label, n]) =>
            `<button role="tab" data-dtab="${k}" aria-selected="${S.dataTab === k}">${esc(label)}${n !== null ? `<span class="count">${n}</span>` : ''}</button>`).join('')}</div>`;
        let body = '';
        switch (S.dataTab) {
            case 'atoms': body = atomsHtml(); break;
            case 'hsqc': body = hsqcHtml(); break;
            case 'hmbc': body = hmbcHtml(); break;
            case 'cosy': body = cosyHtml(); break;
            case 'bonds': body = bondsHtml(); break;
            case 'options': body = optionsHtml(); break;
            case 'lsd': body = lsdHtml(); break;
        }
        return `<div class="panel-head"><h2>${esc(T('lucy.data'))}</h2></div>${bar}${body}`;
    }

    function atomsHtml() {
        const hasHetero = S.ds.atoms.some(a => (L.lookupElement(a.el) || {}).sym !== 'C');
        const els = Object.keys(L.ELEMENTS);
        const rows = [...S.ds.atoms].sort((a, b) => a.id - b.id).map(a => {
            const isC = (L.lookupElement(a.el) || {}).sym === 'C';
            const att = attachOf(a.id);
            return `<tr data-atom="${a.id}">
                <td class="num mono">${a.id}</td>
                <td><select data-f="el">${els.map(e => `<option ${e === a.el ? 'selected' : ''}>${e}</option>`).join('')}${els.includes(a.el) ? '' : `<option selected>${esc(a.el)}</option>`}</select></td>
                <td><select data-f="hyb">${[3, 2, 1].map(h => `<option value="${h}" ${h === a.hyb ? 'selected' : ''}>sp${h === 3 ? '³' : h === 2 ? '²' : ''}</option>`).join('')}</select></td>
                <td><input type="number" data-f="h" min="0" max="4" value="${a.h}" style="width:52px"></td>
                <td><input type="number" data-f="shift" step="0.1" value="${S.ds.shix[a.id] !== undefined ? S.ds.shix[a.id] : ''}" style="width:78px"></td>
                ${hasHetero ? `<td>${isC ? `<select data-f="att">
                    <option value="" ${att === null ? 'selected' : ''}>${esc(T('atoms.unknown'))}</option>
                    <option value="yes" ${att === 'yes' ? 'selected' : ''}>${esc(T('atoms.yes'))}</option>
                    <option value="no" ${att === 'no' ? 'selected' : ''}>${esc(T('atoms.noV'))}</option></select>` : ''}</td>` : ''}
                <td><input type="text" data-f="comment" value="${esc(a.comment || '')}" style="width:100%;min-width:90px"></td>
            </tr>`;
        }).join('');
        const nH = S.ds.atoms.reduce((s, a) => s + a.h, 0);
        return `<p class="hint small">${esc(T('atoms.hint'))}</p>
            <div class="scroll-x" data-keep-scroll="atoms" style="max-height:520px;overflow:auto">
            <table class="data" id="atom-table">
                <thead><tr><th class="num">${esc(T('atoms.no'))}</th><th>${esc(T('atoms.el'))}</th><th>${esc(T('atoms.hyb'))}</th><th>${esc(T('atoms.h'))}</th><th>${esc(T('atoms.shift'))}</th>${hasHetero ? `<th>${esc(T('atoms.hetero'))}</th>` : ''}<th>${esc(T('atoms.comment'))}</th></tr></thead>
                <tbody>${rows}</tbody>
            </table></div>
            <div class="row" style="margin-top:8px">
                <span class="hint small">${esc(S.targetH !== null ? T('atoms.hsum', { sum: nH, target: S.targetH }) : T('atoms.hsumFree', { sum: nH }))}</span>
                <span class="grow"></span>
                <button class="btn small" id="atom-add">${esc(T('atoms.addAtom'))}</button>
                <button class="btn small" id="atom-remove">${esc(T('atoms.removeAtom'))}</button>
            </div>`;
    }

    function hsqcHtml() {
        const own = new Map(S.ds.hsqc.map(x => [x.c, x.h]));
        const rows = [...S.ds.atoms].filter(a => a.h > 0).sort((a, b) => a.id - b.id).map(a => {
            const hs = S.ds.hsqc.filter(x => x.c === a.id);
            if (!hs.length) {
                return `<tr><td class="num mono">${a.id}</td><td class="num">${S.ds.shix[a.id] !== undefined ? I18N.num(S.ds.shix[a.id], 1) : ''}</td><td class="mono" style="color:var(--red)">${esc(T('hsqc.missing'))}</td><td></td></tr>`;
            }
            return hs.map(x => `<tr data-h="${x.h}"><td class="num mono">${a.id}</td><td class="num">${S.ds.shix[a.id] !== undefined ? I18N.num(S.ds.shix[a.id], 1) : ''}</td>
                <td class="mono">H${x.h}</td>
                <td><input type="number" step="0.01" data-f="shih" value="${S.ds.shih[x.h] !== undefined ? S.ds.shih[x.h] : ''}" style="width:78px"></td></tr>`).join('');
        }).join('');
        void own;
        return `<p class="hint small">${esc(T('hsqc.hint'))}</p>
            <table class="data"><thead><tr><th class="num">${esc(T('hsqc.atom'))}</th><th class="num">δC</th><th>${esc(T('hsqc.hno'))}</th><th>${esc(T('hsqc.shiftH'))}</th></tr></thead><tbody>${rows}</tbody></table>
            <div class="row" style="margin-top:8px"><button class="btn small" id="hsqc-fill">${esc(T('hsqc.fill'))}</button></div>`;
    }

    function colHead(a) {
        const sym = (L.lookupElement(a.el) || { sym: a.el }).sym;
        const d = S.ds.shix[a.id];
        return `<th title="${esc(`${a.id} ${sym}${d !== undefined ? ', ' + d + ' ppm' : ''}`)}">${esc(sym === 'C' ? String(a.id) : sym + a.id)}${d !== undefined ? `<span class="sub">${esc(I18N.num(d, 1))}</span>` : ''}</th>`;
    }
    function rowHeadH(x) {
        const d = S.ds.shih[x.h];
        return `<th title="H${x.h} → ${x.c}">${esc(T('grid.rowH', { c: atomLabel(x.c) }))}${d !== undefined ? `<span class="sub">${esc(I18N.num(d, 2))}</span>` : ''}</th>`;
    }

    function specialsHtml(list, kind) {
        const sp = list.filter(x => !(simpleCorr(x) && (kind === 'HMBC' ? x.c.length === 1 && x.h.length === 1 : x.h1.length === 1 && x.h2.length === 1)));
        if (!sp.length) return '';
        const fmt = (ids) => (ids.length === 1 ? ids[0] : `(${ids.join(' ')})`);
        const lines = sp.map(x => kind === 'HMBC'
            ? `HMBC ${fmt(x.c)} ${fmt(x.h)}${x.min !== null ? ' ' + x.min : ''}${x.max !== null ? ' ' + x.max : ''}`
            : `COSY ${fmt(x.h1)} ${fmt(x.h2)}${x.min !== null ? ' ' + x.min : ''}${x.max !== null ? ' ' + x.max : ''}`);
        return `<p class="hint small" style="margin-top:8px">${esc(T('grid.special'))} <code>${lines.map(esc).join('</code>, <code>')}</code></p>`;
    }

    function hmbcHtml() {
        const hs = hList();
        if (!hs.length) return `<p class="hint small">${esc(T('hmbc.hint'))}</p><div class="empty">${esc(T('grid.noH'))}</div>`;
        const atoms = [...S.ds.atoms].sort((a, b) => a.id - b.id);
        const head = `<tr><th></th>${atoms.map(colHead).join('')}</tr>`;
        const special = new Set();
        S.ds.hmbc.forEach(x => { if (!(simpleCorr(x) && x.c.length === 1 && x.h.length === 1)) x.c.forEach(c => x.h.forEach(h => special.add(`${c}:${h}`))); });
        const body = hs.map(x => `<tr>${rowHeadH(x)}${atoms.map(a => {
            if (a.id === x.c) return '<td class="off"></td>';
            const on = findHmbc(a.id, x.h) >= 0;
            const sp = special.has(`${a.id}:${x.h}`);
            return `<td class="${on ? 'on hmbc' : ''} ${sp ? 'special' : ''}" data-c="${a.id}" data-h="${x.h}" title="HMBC ${a.id} ${x.h}">${on ? '●' : ''}</td>`;
        }).join('')}</tr>`).join('');
        return `<p class="hint small">${esc(T('hmbc.hint'))}</p>
            <div class="grid-wrap" data-keep-scroll="hmbc"><table class="cgrid" id="hmbc-grid"><thead>${head}</thead><tbody>${body}</tbody></table></div>
            ${specialsHtml(S.ds.hmbc, 'HMBC')}`;
    }

    function cosyHtml() {
        const hs = hList();
        if (!hs.length) return `<p class="hint small">${esc(T('cosy.hint'))}</p><div class="empty">${esc(T('grid.noH'))}</div>`;
        const head = `<tr><th></th>${hs.map(x => `<th title="H${x.h}">${esc(atomLabel(x.c))}${S.ds.shih[x.h] !== undefined ? `<span class="sub">${esc(I18N.num(S.ds.shih[x.h], 2))}</span>` : ''}</th>`).join('')}</tr>`;
        const body = hs.map((x, r) => `<tr>${rowHeadH(x)}${hs.map((y, c) => {
            if (c <= r || x.c === y.c) return '<td class="off"></td>';
            const on = findCosy(x.h, y.h) >= 0;
            return `<td class="${on ? 'on cosy' : ''}" data-h1="${x.h}" data-h2="${y.h}" title="COSY ${x.h} ${y.h}">${on ? '●' : ''}</td>`;
        }).join('')}</tr>`).join('');
        return `<p class="hint small">${esc(T('cosy.hint'))}</p>
            <div class="grid-wrap" data-keep-scroll="cosy"><table class="cgrid" id="cosy-grid"><thead>${head}</thead><tbody>${body}</tbody></table></div>
            ${specialsHtml(S.ds.cosy, 'COSY')}`;
    }

    function bondsHtml() {
        const atoms = [...S.ds.atoms].sort((a, b) => a.id - b.id);
        const head = `<tr><th></th>${atoms.map(colHead).join('')}</tr>`;
        const body = atoms.map((a, r) => `<tr><th>${esc(atomLabel(a.id))}</th>${atoms.map((b, c) => {
            if (c >= r) return '<td class="off"></td>';
            const on = findBond(a.id, b.id) >= 0;
            return `<td class="${on ? 'on bond' : ''}" data-a="${a.id}" data-b="${b.id}" title="BOND ${a.id} ${b.id}">${on ? '●' : ''}</td>`;
        }).join('')}</tr>`).join('');
        return `<p class="hint small">${esc(T('bonds.hint'))}</p>
            <div class="grid-wrap" data-keep-scroll="bonds"><table class="cgrid" id="bond-grid"><thead>${head}</thead><tbody>${body}</tbody></table></div>`;
    }

    function optionsHtml() {
        const mr = S.ds.minRing || 3;
        const elim = S.ds.elim || { n: 0, b: 4 };
        return `
            <div class="option-row"><label for="opt-minring">${esc(T('opt.minRing'))}</label>
                <select id="opt-minring">${[3, 4, 5, 6, 7].map(v => `<option value="${v}" ${v === mr ? 'selected' : ''}>${v === 3 ? esc(T('opt.any')) : v}</option>`).join('')}</select>
                <span class="hint">${esc(T('opt.minRingHint'))}</span></div>
            <div class="option-row"><label><input type="checkbox" id="opt-nohh" ${noHHOn() ? 'checked' : ''}> ${esc(T('opt.noHH'))}</label>
                <span class="hint">${esc(T('opt.noHHHint'))}</span></div>
            <div class="option-row"><label><input type="checkbox" id="opt-bredt" ${S.ds.brul === 0 ? '' : 'checked'}> ${esc(T('opt.bredt'))}</label>
                <span class="hint">${esc(T('opt.bredtHint'))}</span></div>
            <div class="option-row"><label>${esc(T('opt.elimLabel'))}</label>
                <span class="row small">${esc(T('opt.count'))} <input type="number" id="opt-elim-n" min="0" max="9" value="${elim.n}" style="width:56px">
                ${esc(T('opt.bondsMax'))} <input type="number" id="opt-elim-b" min="4" max="9" value="${elim.b || 4}" style="width:56px"></span>
                <span class="hint">${esc(T('opt.elimHint'))}</span></div>
            <h3 style="font-size:14px;margin:16px 0 4px">${esc(T('opt.search'))}</h3>
            <div class="option-row"><label><input type="checkbox" id="opt-skip" ${S.skipSatisfied ? 'checked' : ''}> ${esc(T('opt.skipSat'))}</label>
                <span class="hint">${esc(T('opt.skipSatHint'))}</span></div>
            <div class="option-row"><label><input type="checkbox" id="opt-memo" ${S.memoLeaves ? 'checked' : ''}> ${esc(T('opt.memo'))}</label>
                <span class="hint">${esc(T('opt.memoHint'))}</span></div>
            <div class="option-row"><label><input type="checkbox" id="opt-allpi" ${S.allPi ? 'checked' : ''}> ${esc(T('opt.allPi'))}</label>
                <span class="hint">${esc(T('opt.allPiHint'))}</span></div>
            <h3 style="font-size:14px;margin:16px 0 4px">${esc(T('opt.preprocess'))}</h3>
            <p class="hint small" style="margin:0 0 6px">${esc(T('opt.preprocessHint'))}</p>
            <button class="btn small" id="opt-preprocess">${esc(T('opt.preprocessRun'))}</button>
            ${S.preprocessLog ? `<div class="log" style="margin-top:8px">${esc(S.preprocessLog)}</div>` : ''}`;
    }

    function lsdHtml() {
        const warns = (S.parseWarnings || []).map(w => `<li>${esc(T('lsd.line', { n: w.line }))}: ${esc(w.text)}</li>`).join('');
        const notes = S.problem ? S.problem.notes.map(n => `<li>${esc(n)}</li>`).join('') : '';
        return `<p class="hint small">${esc(T('lsd.hint'))}</p>
            <textarea id="lsd-text" rows="22" spellcheck="false">${esc(S.lsdText || '')}</textarea>
            <div class="row" style="margin-top:8px"><button class="btn small primary" id="lsd-apply">${esc(T('lsd.apply'))}</button></div>
            ${warns || notes ? `<p class="small" style="margin:10px 0 0">${esc(T('lsd.warnings'))}</p><ul class="warnings">${warns}${notes}</ul>` : ''}`;
    }

    // ---- run panel
    function runPanelHtml() {
        const P = S.problem;
        const st = S.run ? S.run.state : null;
        const c = st ? st.counters : null;
        const disabled = !P ? 'disabled' : '';
        const busy = S.busy || S.playing;
        const speeds = [[600, T('run.slow')], [250, T('run.medium')], [80, T('run.fast')], [15, T('run.veryfast')]];
        const controls = `
            <div class="run-controls">
                <button class="btn primary" id="run-step" ${disabled} ${S.busy ? 'disabled' : ''}>${esc(T('run.step'))}</button>
                <button class="btn" id="run-play" ${disabled} ${S.busy ? 'disabled' : ''}>${esc(S.playing ? T('run.pause') : T('run.play'))}</button>
                <select id="run-speed" aria-label="${esc(T('run.speed'))}">${speeds.map(([v, l]) => `<option value="${v}" ${S.speed === v ? 'selected' : ''}>${esc(l)}</option>`).join('')}</select>
                <button class="btn" id="run-next" ${disabled} ${busy ? 'disabled' : ''}>${esc(T('run.next'))}</button>
                <button class="btn" id="run-all" ${disabled} ${busy ? 'disabled' : ''}>${esc(T('run.all'))}</button>
                ${S.busy ? `<button class="btn danger" id="run-cancel">${esc(T('run.stop'))}</button>` : ''}
                <button class="btn small" id="run-reset" ${disabled}>${esc(T('run.reset'))}</button>
            </div>`;
        if (!P) {
            return `<div class="panel-head"><h2>${esc(T('lucy.run'))}</h2></div>${controls}
                <div class="status error"><b>${esc(T('run.problem'))}</b><br>${esc(S.problemError || '').replace(/\n/g, '<br>')}</div>`;
        }
        const counters = c ? `
            <div class="counters">
                <div class="counter"><div class="v">${c.interpretations.toLocaleString()}</div><div class="k">${esc(T('run.interpretations'))}</div></div>
                <div class="counter"><div class="v">${c.rejectedInterpretations.toLocaleString()}</div><div class="k">${esc(T('run.rejected'))}</div></div>
                <div class="counter"><div class="v">${(c.leaves - c.repeatedLeaves).toLocaleString()}</div><div class="k">${esc(T('run.leaves'))}</div></div>
                <div class="counter"><div class="v">${c.nodes.toLocaleString()}</div><div class="k">${esc(T('run.nodes'))}</div></div>
                <div class="counter"><div class="v">${c.completed.toLocaleString()}</div><div class="k">${esc(T('run.complete'))}</div></div>
                <div class="counter hl"><div class="v">${S.solutions.length}</div><div class="k">${esc(T('run.solutions'))}</div></div>
                <div class="counter hl"><div class="v">${S.groups.size}</div><div class="k">${esc(T('run.distinct'))}</div></div>
                ${st.finished && S.elapsed ? `<div class="counter"><div class="v">${S.elapsed < 1000 ? Math.round(S.elapsed) + ' ms' : I18N.num(S.elapsed / 1000, 1) + ' s'}</div><div class="k">${esc(T('run.time'))}</div></div>` : ''}
            </div>` : '';
        const msg = S.message || T('run.ready');
        const fastNote = S.runKind === 'fast' ? `<p class="hint small" style="margin:6px 0 0">${esc(T('run.fastNote'))}</p>` : '';
        return `<div class="panel-head"><h2>${esc(T('lucy.run'))}</h2></div>
            ${controls}
            ${counters}
            <div class="status run-message ${S.messageKind}">${esc(msg)}</div>
            ${fastNote}
            ${treeHtml()}
            ${matrixHtml()}`;
    }

    function treeHtml() {
        const P = S.problem;
        if (!P.signals.length) return `<p class="hint small">${esc(T('run.noSignals'))}</p>`;
        const st = S.run && S.runKind === 'trace' ? S.run.state : null;
        const choiceByK = new Map();
        if (st) st.choices.forEach(ch => choiceByK.set(ch.k, ch));
        const cur = st && !st.finished ? st.signalIndex : -1;
        const lab = (i) => atomLabel(P.atoms[i].id);
        const rows = P.signals.map((s, k) => {
            const ch = choiceByK.get(k);
            let state = '';
            if (ch && ch.satisfied) state = `<span class="choice">✓ ${I18N.lang === 'de' ? 'schon erfüllt' : 'already satisfied'}</span>`;
            else if (ch && ch.ok) {
                const o = ch.option;
                if (o.elim) state = '<span class="choice">ELIM</span>';
                else if (o.later) state = '<span class="choice">…</span>';
                else state = `<span class="choice">${JLABEL(o.d + s.jOffset)} ${o.path.map(lab).join('–')}</span>`;
            }
            let alts = '';
            if (k === cur && st && st.phase === 'interpret' && S.run) {
                const opts = S.run.optionsOf(k);
                const status = S.altStatus[k] || {};
                const shown = opts.length > 60 ? opts.slice(0, 60) : opts;
                alts = `<div class="alts">${shown.map(o => {
                    const key = optionKey(o);
                    const isNow = ch && optionKey(ch.option) === key;
                    const cls = isNow ? (ch.ok ? 'now' : 'now no') : status[key] === 'no' ? 'no' : status[key] === 'yes' ? 'done' : '';
                    const text = o.elim ? 'ELIM' : o.later ? '…' : o.d === 1 ? `${JLABEL(1 + s.jOffset)}` : o.d === 2 ? `${JLABEL(2 + s.jOffset)}·${lab(o.path[1])}` : `${JLABEL(o.d + s.jOffset)}·${o.path.slice(1, -1).map(lab).join(',')}`;
                    return `<span class="alt ${cls}">${esc(text)}</span>`;
                }).join('')}${opts.length > shown.length ? `<span class="alt">+${opts.length - shown.length}</span>` : ''}</div>`;
            }
            const pending = !ch && k > cur && cur >= 0;
            return `<div class="sig ${s.kind.toLowerCase()} ${k === cur ? 'current' : ''} ${pending ? 'pending' : ''}" data-k="${k}">
                <span class="no">${k + 1}</span><span class="lbl">${esc(s.label)}</span><span class="state">${state}${alts}</span></div>`;
        }).join('');
        const phase = st && st.phase === 'complete' ? `<div class="phase">${esc(T('run.completion'))}</div>` : '';
        return `<div class="eyebrow" style="margin:10px 0 4px">${esc(T('run.tree'))}</div>
            <p class="hint small" style="margin:0 0 6px">${esc(T('run.treeHint'))}</p>
            <div class="tree" data-keep-scroll="tree">${rows}${phase}</div>`;
    }

    function scrollTreeToCurrent() {
        const tree = S.el && S.el.querySelector('.tree');
        const cur = tree && tree.querySelector('.sig.current');
        if (!tree || !cur) return;
        const top = cur.offsetTop - tree.offsetTop;
        if (top < tree.scrollTop || top > tree.scrollTop + tree.clientHeight - 40) tree.scrollTop = Math.max(0, top - 60);
    }

    function matrixHtml() {
        const P = S.problem;
        const N = P.n;
        const sel = S.selected !== null ? S.solutions[S.selected] : null;
        const st = S.run ? S.run.state : null;
        // upper triangle: constraints
        const near = new Set(), cosyC = new Set(), bondC = new Set();
        const key = (i, j) => (i < j ? `${i}-${j}` : `${j}-${i}`);
        P.signals.forEach(s => s.pairs.forEach(([a, b]) => (s.kind === 'COSY' ? cosyC : near).add(key(a, b))));
        P.fixed.forEach(f => (f.origin === 'COSY' ? cosyC : bondC).add(key(f.i, f.j)));
        let order = null;
        if (sel) {
            order = new Map();
            sel.bonds.forEach(([i, j, o]) => order.set(key(i, j), o));
        }
        const cur = st && st.cell && !sel ? st.cell : null;
        const lastFail = S.lastEvent && S.lastEvent.type === 'cell' && S.lastEvent.ok === false;
        const head = `<tr><th></th>${P.atoms.map(a => `<th class="${a.hetero ? 'hetero' : ''}" title="${esc(`${a.id} ${a.sym} sp${a.hyb === 3 ? '3' : a.hyb === 2 ? '2' : ''} H${a.h}`)}">${esc(atomLabel(a.id))}</th>`).join('')}</tr>`;
        const rows = P.atoms.map((a, i) => `<tr><th class="${a.hetero ? 'hetero' : ''}">${esc(atomLabel(a.id))}</th>${P.atoms.map((b, j) => {
            if (i === j) return '<td class="diag"></td>';
            const k = key(i, j);
            if (i < j) {
                const cls = near.has(k) ? 'near' : cosyC.has(k) ? 'cosyc' : bondC.has(k) ? 'bondc' : '';
                const txt = near.has(k) ? '≤2' : cosyC.has(k) ? '1' : bondC.has(k) ? '1' : '';
                return `<td class="upper ${cls}">${txt}</td>`;
            }
            let v = 0, o = 0;
            if (sel) { v = order.get(k) || 0; }
            else if (st) { v = st.bond[i * N + j]; o = st.origin[i * N + j]; }
            else {
                const f = P.fixed.find(f2 => key(f2.i, f2.j) === k);
                if (f) { v = 1; o = f.origin === 'COSY' ? 2 : 1; }
            }
            const ocls = o === 1 ? 'o-bond' : o === 2 ? 'o-cosy' : o === 3 ? 'o-hmbc' : v ? 'b1' : '';
            const curCls = cur && cur[0] === i && cur[1] === j ? (lastFail ? 'curfail' : 'cur') : '';
            return `<td class="${ocls} ${v && !ocls ? 'b1' : ''} ${curCls}">${v || '·'}</td>`;
        }).join('')}</tr>`).join('');
        const title = sel ? T('run.matrixSolution', { n: sel.index }) : T('run.matrix');
        return `<div class="row" style="margin-top:14px"><span class="eyebrow">${esc(title)}</span>${sel ? `<button class="btn small" id="matrix-back">${esc(T('run.backToRun'))}</button>` : ''}</div>
            <div class="matrix-wrap"><table class="bm"><thead>${head}</thead><tbody>${rows}</tbody></table></div>
            <div class="legend">
                <span><i style="background:var(--ochre)"></i>${esc(T('legend.bond'))}</span>
                <span><i style="background:var(--blue)"></i>${esc(T('legend.cosy'))}</span>
                <span><i style="background:var(--red)"></i>${esc(T('legend.hmbc'))}</span>
                <span><i style="background:var(--ink-soft)"></i>${esc(T('legend.gen'))}</span>
                <span><i style="background:var(--red-soft)"></i>${esc(T('legend.near'))}</span>
            </div>`;
    }

    // ---- solutions
    function solutionsHtml() {
        const list = S.onlyDistinct ? [...S.groups.values()].map(g => ({ sol: g.first, count: g.count })) : S.solutions.map(s => ({ sol: s, count: 1 }));
        const LIMIT = 120;
        const shown = list.slice(0, LIMIT);
        const P = S.problem;
        const cards = shown.map(({ sol, count }) => {
            let svg = null;
            if (root.Depict && root.Depict.isReady()) {
                const atoms = P.atoms.map(a => ({ sym: a.sym, h: a.h, charge: a.charge, id: a.id }));
                svg = root.Depict.structureSvg(atoms, sol.bonds, { numbers: S.numbers, width: 240, height: 180 });
            }
            const idx = S.solutions.indexOf(sol);
            return `<div class="card ${S.selected === idx ? 'selected' : ''}" data-sol="${idx}" tabindex="0">
                <span class="tag">${esc(T('sol.no', { n: sol.index }))}</span>
                <div class="pic">${svg || `<span class="hint small">${esc(T('sol.rdkitMissing'))}</span>`}</div>
                <div class="meta">${esc(sol.canonical || sol.smiles)}</div>
                ${S.onlyDistinct && count > 1 ? `<div class="dup">${esc(T('sol.times', { k: count }))}</div>` : ''}
            </div>`;
        }).join('');
        return `<div class="solutions-head">
                <h2 style="font-size:16px;margin:0">${esc(T('sol.title'))}</h2>
                <span class="hint small">${S.solutions.length ? esc(T('sol.summary', { s: S.solutions.length, d: S.groups.size })) : ''}</span>
                <span class="grow"></span>
                <label class="small"><input type="checkbox" id="sol-distinct" ${S.onlyDistinct ? 'checked' : ''}> ${esc(T('sol.onlyDistinct'))}</label>
                <label class="small"><input type="checkbox" id="sol-numbers" ${S.numbers ? 'checked' : ''}> ${esc(T('sol.numbers'))}</label>
                <button class="btn small" id="sol-download" ${S.solutions.length ? '' : 'disabled'}>${esc(T('sol.download'))}</button>
            </div>
            ${S.solutions.length ? `<div class="gallery">${cards}</div>${list.length > LIMIT ? `<p class="hint small">${esc(T('sol.more', { n: LIMIT }))}</p>` : ''}` : `<div class="empty">${esc(T('sol.none'))}</div>`}`;
    }

    // ------------------------------------------------------------------ events

    function $(sel) { return S.el.querySelector(sel); }

    function bindDatasetBar() {
        const ex = $('#lucy-example');
        if (ex) ex.addEventListener('change', () => { if (ex.value) loadExample(ex.value); });
        const nb = $('#lucy-new');
        if (nb) nb.addEventListener('click', () => newFromFormula($('#lucy-formula').value));
        const fi = $('#lucy-formula');
        if (fi) fi.addEventListener('keydown', (e) => { if (e.key === 'Enter') newFromFormula(fi.value); });
        const file = $('#lucy-file');
        if (file) file.addEventListener('change', () => {
            const f = file.files && file.files[0];
            if (!f) return;
            f.text().then(text => loadText(text, f.name));
        });
        const save = $('#lucy-save');
        if (save) save.addEventListener('click', () => {
            const text = L.writeLSD(S.ds);
            download(text, (S.name || 'weblucy').replace(/\.lsd$/i, '') + '.lsd', 'text/plain');
        });
    }

    function bindData() {
        S.el.querySelectorAll('[data-dtab]').forEach(b => b.addEventListener('click', () => {
            S.dataTab = b.dataset.dtab;
            if (S.dataTab === 'lsd') S.lsdText = L.writeLSD(S.ds);
            const panel = $('#lucy-data');
            panel.innerHTML = dataPanelHtml();
            bindData();
        }));
        const at = $('#atom-table');
        if (at) at.addEventListener('change', (e) => {
            const tr = e.target.closest('tr[data-atom]');
            if (!tr) return;
            const a = atomById(+tr.dataset.atom);
            const f = e.target.dataset.f;
            const v = e.target.value;
            if (f === 'el') a.el = v;
            else if (f === 'hyb') a.hyb = +v;
            else if (f === 'h') a.h = Math.max(0, Math.min(4, parseInt(v, 10) || 0));
            else if (f === 'shift') { if (v === '') delete S.ds.shix[a.id]; else S.ds.shix[a.id] = parseFloat(v); }
            else if (f === 'att') setAttach(a.id, v || null);
            else if (f === 'comment') a.comment = v;
            datasetChanged();
        });
        const add = $('#atom-add');
        if (add) add.addEventListener('click', () => {
            const id = S.ds.atoms.reduce((m, a) => Math.max(m, a.id), 0) + 1;
            S.ds.atoms.push({ id, el: 'C', hyb: 3, h: 0, charge: 0, comment: '' });
            datasetChanged();
        });
        const rem = $('#atom-remove');
        if (rem) rem.addEventListener('click', () => {
            if (!S.ds.atoms.length) return;
            const id = S.ds.atoms.reduce((m, a) => Math.max(m, a.id), 0);
            const used = S.ds.hmbc.some(x => x.c.includes(id) || x.h.includes(id)) || S.ds.cosy.some(x => x.h1.includes(id) || x.h2.includes(id)) ||
                S.ds.bonds.some(b => b.a === id || b.b === id) || S.ds.props.some(p => p.target === id);
            if (used) { setMsg(T('atoms.removeBlocked'), 'warn'); renderRunLight(); return; }
            S.ds.atoms = S.ds.atoms.filter(a => a.id !== id);
            S.ds.hsqc = S.ds.hsqc.filter(x => x.c !== id);
            delete S.ds.shix[id];
            datasetChanged();
        });
        const fill = $('#hsqc-fill');
        if (fill) fill.addEventListener('click', () => {
            S.ds.atoms.filter(a => a.h > 0 && !S.ds.hsqc.some(x => x.c === a.id)).forEach(a => S.ds.hsqc.push({ c: a.id, h: a.id, comment: '' }));
            S.ds.hsqc.sort((a, b) => a.c - b.c);
            datasetChanged();
        });
        S.el.querySelectorAll('input[data-f="shih"]').forEach(inp => inp.addEventListener('change', () => {
            const h = +inp.closest('tr').dataset.h;
            if (inp.value === '') delete S.ds.shih[h]; else S.ds.shih[h] = parseFloat(inp.value);
            datasetChanged();
        }));
        const hg = $('#hmbc-grid');
        if (hg) hg.addEventListener('click', (e) => {
            const td = e.target.closest('td[data-c]');
            if (!td) return;
            const c = +td.dataset.c, h = +td.dataset.h;
            const i = findHmbc(c, h);
            if (i >= 0) S.ds.hmbc.splice(i, 1);
            else S.ds.hmbc.push({ c: [c], h: [h], min: null, max: null, comment: '', line: 0 });
            datasetChanged();
        });
        const cg = $('#cosy-grid');
        if (cg) cg.addEventListener('click', (e) => {
            const td = e.target.closest('td[data-h1]');
            if (!td) return;
            const h1 = +td.dataset.h1, h2 = +td.dataset.h2;
            const i = findCosy(h1, h2);
            if (i >= 0) S.ds.cosy.splice(i, 1);
            else S.ds.cosy.push({ h1: [h1], h2: [h2], min: null, max: null, comment: '', line: 0 });
            datasetChanged();
        });
        const bg = $('#bond-grid');
        if (bg) bg.addEventListener('click', (e) => {
            const td = e.target.closest('td[data-a]');
            if (!td) return;
            const a = +td.dataset.a, b = +td.dataset.b;
            const i = findBond(a, b);
            if (i >= 0) S.ds.bonds.splice(i, 1);
            else S.ds.bonds.push({ a: Math.min(a, b), b: Math.max(a, b), comment: '' });
            datasetChanged();
        });
        const mr = $('#opt-minring');
        if (mr) mr.addEventListener('change', () => { S.ds.minRing = +mr.value; datasetChanged(); });
        const nohh = $('#opt-nohh');
        if (nohh) nohh.addEventListener('change', () => { setNoHH(nohh.checked); datasetChanged(); });
        const br = $('#opt-bredt');
        if (br) br.addEventListener('change', () => { if (br.checked) delete S.ds.brul; else S.ds.brul = 0; datasetChanged(); });
        const en = $('#opt-elim-n'), eb = $('#opt-elim-b');
        const elimChange = () => {
            const n = parseInt(en.value, 10) || 0;
            const b = Math.max(4, parseInt(eb.value, 10) || 4);
            S.ds.elim = n > 0 ? { n, b } : null;
            datasetChanged();
        };
        if (en) en.addEventListener('change', elimChange);
        if (eb) eb.addEventListener('change', elimChange);
        const sk = $('#opt-skip');
        if (sk) sk.addEventListener('change', () => { S.skipSatisfied = sk.checked; onReset(); });
        const me = $('#opt-memo');
        if (me) me.addEventListener('change', () => { S.memoLeaves = me.checked; onReset(); });
        const ap2 = $('#opt-allpi');
        if (ap2) ap2.addEventListener('change', () => { S.allPi = ap2.checked; onReset(); });
        const pp = $('#opt-preprocess');
        if (pp) pp.addEventListener('click', preprocess);
        const ap = $('#lsd-apply');
        if (ap) ap.addEventListener('click', () => loadText($('#lsd-text').value, S.name, true));
    }

    function bindRun() {
        const on = (id, f) => { const b = $(id); if (b) b.addEventListener('click', f); };
        on('#run-step', onStep);
        on('#run-play', onPlay);
        on('#run-next', onNext);
        on('#run-all', onAll);
        on('#run-cancel', onCancel);
        on('#run-reset', onReset);
        on('#matrix-back', () => { S.selected = null; render(); });
        const sp = $('#run-speed');
        if (sp) sp.addEventListener('change', () => { S.speed = +sp.value; });
    }

    function bindSolutions() {
        const d = $('#sol-distinct');
        if (d) d.addEventListener('change', () => { S.onlyDistinct = d.checked; render(); });
        const n = $('#sol-numbers');
        if (n) n.addEventListener('change', () => { S.numbers = n.checked; render(); });
        const dl = $('#sol-download');
        if (dl) dl.addEventListener('click', () => {
            const lines = S.solutions.map(s => `${s.canonical || s.smiles}\t${(S.name || 'weblucy').replace(/\.lsd$/i, '')}_${s.index}`);
            download(lines.join('\n') + '\n', (S.name || 'weblucy').replace(/\.lsd$/i, '') + '-solutions.smi', 'text/plain');
        });
        S.el.querySelectorAll('.card[data-sol]').forEach(card => {
            const pick = () => {
                const i = +card.dataset.sol;
                S.selected = S.selected === i ? null : i;
                stopTimers();
                render();
                const m = $('.matrix-wrap');
                if (m && S.selected !== null) m.scrollIntoView({ block: 'nearest', behavior: 'smooth' });
            };
            card.addEventListener('click', pick);
            card.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(); } });
        });
    }

    function download(text, filename, type) {
        const blob = new Blob([text], { type });
        const url = URL.createObjectURL(blob);
        const a = document.createElement('a');
        a.href = url;
        a.download = filename;
        document.body.appendChild(a);
        a.click();
        a.remove();
        setTimeout(() => URL.revokeObjectURL(url), 1000);
    }

    // ------------------------------------------------------------------ loading

    function loadText(text, name, fromEditor) {
        stopTimers();
        S.ds = L.parseLSD(text);
        S.parseWarnings = S.ds.warnings;
        S.name = name || '';
        S.targetH = null;
        S.preprocessLog = '';
        S.lsdText = text;
        if (!fromEditor) S.dataTab = 'atoms';
        datasetChanged({ keepText: true });
    }

    function loadExample(file) {
        stopTimers();
        S.el.querySelector('.lucy-top') && setMsg(T('lucy.loading', { name: file }));
        return fetch('examples/' + file).then(r => {
            if (!r.ok) throw new Error(r.status);
            return r.text();
        }).then(text => {
            loadText(text, file);
            if (root.history && root.history.replaceState) root.history.replaceState(null, '', '#lucy/' + file.replace(/\.lsd$/, ''));
        }).catch(() => {
            S.el.insertAdjacentHTML('afterbegin', `<div class="status error" style="margin-bottom:10px">${esc(T('lucy.loadFailed', { name: file }))}</div>`);
        });
    }

    function newFromFormula(formula) {
        try {
            const { dataset, totalH } = L.datasetFromFormula(String(formula || '').trim());
            stopTimers();
            S.ds = dataset;
            S.parseWarnings = [];
            S.name = String(formula).trim();
            S.targetH = totalH;
            S.preprocessLog = '';
            S.dataTab = 'atoms';
            datasetChanged();
        } catch (e) {
            const fi = $('#lucy-formula');
            if (fi) { fi.style.borderColor = 'var(--red)'; fi.title = e.message; }
        }
    }

    // ------------------------------------------------------------------ mount

    function mount(el, initial) {
        S.el = el;
        render();
        root.Depict.load().then(() => { regroup(); render(); }).catch(() => { /* drawings stay empty */ });
        I18N.onChange(() => render());
        if (initial) loadExample(initial.endsWith('.lsd') ? initial : initial + '.lsd');
    }

    root.LucyUI = { mount, loadExample, loadText, preprocess, state: S, EXAMPLES };
})(this);
