/**
 * WebLucy: page shell. Tabs with hash routing (#lucy, #lucy/<example>, #matrix, #about),
 * language toggle and the "about" page.
 */
(function (root) {
    'use strict';
    const I18N = root.I18N;

    I18N.add({
        'app.tagline': ['Strukturaufklärung aus 2D-NMR-Korrelationen', 'Structure elucidation from 2D NMR correlations'],
        'app.langTitle': ['Switch to English', 'Auf Deutsch umschalten'],
        'app.home': ['Zur Startseite', 'To the front page'],
        'app.footerRdkit': ['Strukturzeichnung mit RDKit.js, lokal im Browser', 'Structure drawing with RDKit.js, locally in the browser'],
        'tab.lucy': ['LUCY', 'LUCY'],
        'tab.matrix': ['Bindungsmatrix', 'Bond matrix'],
        'tab.about': ['Über', 'About'],
        'about.html': [`
<h1>WebLucy</h1>
<p>WebLucy bestimmt die Konstitution eines Moleküls aus seiner Summenformel und aus 2D-NMR-Korrelationen (HSQC, HMBC, COSY).
Es ist eine Neufassung von <b>LUCY</b>, dem Programm aus der Doktorarbeit von Christoph Steinbeck (Bonn 1995) [1],
als Lehrwerkzeug für die Vorlesung Chemieinformatik. Die Eingabe folgt dem Format von <b>LSD</b> (Nuzillard) [2].</p>

<h2>Wie LUCY sucht</h2>
<ol>
<li><b>Feste Bindungen.</b> Bindungen, die man schon kennt (<code>BOND</code>), und Bindungen aus dem HH-COSY
(<code>COSY</code>: H–C–C–H, die beiden C sind verbunden) stehen von Anfang an in der Bindungsmatrix.</li>
<li><b>HMBC deuten.</b> Ein HMBC-Kreuzsignal sagt: Atom a liegt zwei oder drei Bindungen von einem H an Atom b entfernt.
LUCY probiert für jedes Signal beide Deutungen: ²J heißt, a und b sind direkt verbunden; ³J heißt, ein drittes Atom X liegt
dazwischen, für jedes mögliche X. Bekäme ein Atom dabei zu viele Bindungen, wird die Deutung gestrichen. So entsteht ein
Entscheidungsbaum.</li>
<li><b>Vervollständigen.</b> Sind alle Signale gedeutet, füllt eine Tiefensuche mit Rücksprung die übrigen Zellen der unteren
Hälfte der Matrix, Spalte für Spalte. Am Ende jeder Spalte muss das Atom genau seine Bindigkeit haben, sonst wird der Zweig
abgeschnitten.</li>
<li><b>Prüfen.</b> Zusammenhang, alle Korrelationen, Ringgrößen und Nachbarschaftsbedingungen. Zuletzt werden die
Doppel- und Dreifachbindungen auf die sp²- und sp-Atome verteilt.</li>
</ol>
<p>Wie MOL, der Strukturgenerator von 1995, rechnet WebLucy auf dem Gerüst aus Einfachbindungen: Ein sp²-Atom hat eine
Bindung weniger zu vergeben, ein sp-Atom zwei.</p>

<h2>Was gegenüber 1995 besser ist</h2>
<ul>
<li>Duplikate werden über kanonische SMILES erkannt. LUCY verglich Morgan-Zahlen ohne Element und H-Zahl und hielt deshalb
verschiedene Verbindungen mit gleichem Gerüst für Duplikate (Beispiel „C₄H₁₀O-Ether“).</li>
<li>Ein HMBC-Signal zwischen den beiden höchstnummerierten C-Atomen ließ die Suche in MOL über das Ende der Matrix laufen;
hier nicht.</li>
<li>Die Mehrfachbindungen werden tatsächlich verteilt. LUCY behandelte jede Bindung, auch jede aus einer HMBC-Deutung, als
Einfachbindung und senkte nur die Bindigkeit der sp²-Atome; ob sich diese am Ende zu Doppelbindungen paaren ließen, prüfte es nicht.
So meldete es auch unmögliche Gerüste (in der Arbeit etwa bei Acanthifolin 24 statt 8 Lösungen).</li>
<li>Schon erfüllte Signale werden nicht neu gedeutet, und dieselbe Teilmatrix wird nur einmal vervollständigt (abschaltbar).</li>
<li>Bredt-Regel wie in LSD.</li>
<li>Ausnahmen für lange Kopplungen wie in LSD (<code>ELIM n b</code>): Bis zu n Korrelationen dürfen über mehr als drei
Bindungen laufen, höchstens über b. Gedeutet werden sie dabei nicht; erst an der fertigen Struktur wird geprüft, ob die
Atome wirklich so weit auseinanderliegen. Wer dagegen in der HMBC-Zeile selbst eine Pfadlänge angibt (etwa
<code>HMBC 6 8 2 4</code>), bekommt die Wege über zwei Brückenatome als eigene Deutungen.</li>
</ul>
<p>Bei allen Lehrbeispielen und zehn Datensätzen aus der Doktorarbeit findet WebLucy dieselben Konstitutionen wie LSD 3.5.</p>

<h2>Wo WebLucy bewusst anders rechnet als LSD</h2>
<ul>
<li><b>Pfadlängen gelten wörtlich.</b> <code>HMBC c h 2 4</code> heißt bei WebLucy immer zwei bis vier Bindungen. LSD lässt
mehr als drei Bindungen nur zu, wenn die Datei einen <code>ELIM</code>-Befehl enthält, und zählt sonst stillschweigend nur bis
drei. WebLucy meldet solche Zeilen beim Einlesen.</li>
<li><b>COSY über vier Bindungen.</b> LSD rechnet eine COSY-Korrelation, die ausdrücklich über fünf oder mehr Bindungen laufen
darf, auf die <code>ELIM</code>-Ausnahmen an; WebLucy nicht.</li>
</ul>
<p>Mit solchen Dateien kann WebLucy also mehr Lösungen finden als LSD. Ohne diese Fälle stimmen die Lösungsmengen überein.</p>

<h2>Echte Datensätze: der Ailsa-Benchmark</h2>
<p>Unter „Ailsa-Benchmark (nmrXiv)“ stehen {benchCount} Datensätze organischer Verbindungen aus
<a href="https://nmrxiv.org" target="_blank" rel="noopener">nmrXiv</a>. Ihre LSD-Eingaben haben die Sprachmodell-Agenten
von <a href="https://github.com/steinbeck/ailsa" target="_blank" rel="noopener">Ailsa</a> beim blinden Lösen aufgestellt;
sie stammen aus dem <a href="https://steinbeck.github.io/ailsa-benchmark/" target="_blank" rel="noopener">Ailsa-Benchmark-Explorer</a>
(CC BY 4.0). Aufgenommen sind die Fälle, in denen die veröffentlichte Struktur unter den Lösungen ist und WebLucy alle
Lösungen in wenigen Sekunden findet. Die veröffentlichte Struktur zeigt WebLucy erst auf Knopfdruck. Spektren und
Strukturen gehören zu den verlinkten nmrXiv-Datensätzen; wer die Daten nutzt, zitiert LSD und Ailsa.</p>

<h2>Unterstützte LSD-Befehle</h2>
<p><code>MULT</code>, <code>HSQC</code>/<code>HMQC</code>, <code>HMBC</code> (auch mit Pfadlängen und Atomgruppen in Klammern),
<code>COSY</code>, <code>BOND</code>, <code>ELIM</code>, <code>SHIX</code>, <code>SHIH</code>, Listen (<code>LIST</code>, <code>ELEM</code>,
<code>HETE</code>, <code>CARB</code>, <code>SP2</code>, <code>SP3</code>, <code>QUAT</code>, <code>CH</code>, <code>CH2</code>, <code>CH3</code>),
<code>PROP</code>, <code>BRUL</code> und Ringfilter (<code>DEFF … "Filters/ring3"</code> mit <code>FEXP</code>).
Andere Teilstrukturfilter werden gemeldet und übergangen.</p>

<h2>Die Bindungsmatrix</h2>
<p>Die Ansicht „Bindungsmatrix“ ist das ursprüngliche WebLucy: Aus einer Summenformel legt sie die Bindungsmatrix an und füllt
sie Bindung für Bindung, ohne spektroskopische Daten. Sie zeigt, warum man Duplikate erkennen muss.</p>

<h2>Literatur</h2>
<p>[1] C. Steinbeck, LUCY – A Program for Structure Elucidation from NMR Correlation Experiments,
<i>Angew. Chem. Int. Ed. Engl.</i> <b>1996</b>, 35, 1984–1986,
<a href="https://doi.org/10.1002/anie.199619841" target="_blank" rel="noopener">doi:10.1002/anie.199619841</a>.<br>
[2] J.-M. Nuzillard, G. Massiot, Logic for Structure Determination, <i>Tetrahedron</i> <b>1991</b>, 47, 3655–3664;
LSD: <a href="https://nuzillard.github.io/LSD/" target="_blank" rel="noopener">nuzillard.github.io/LSD</a>.<br>
[3] Strukturzeichnung und kanonische SMILES: <a href="https://www.rdkitjs.com/" target="_blank" rel="noopener">RDKit.js</a> (BSD-Lizenz).<br>
Für vollständige Strukturerzeugung aus der Summenformel: <a href="https://github.com/StructureGenerator/surge" target="_blank" rel="noopener">Surge</a>.</p>
`, `
<h1>WebLucy</h1>
<p>WebLucy determines the constitution of a molecule from its molecular formula and 2D NMR correlations (HSQC, HMBC, COSY).
It is a new version of <b>LUCY</b>, the program of Christoph Steinbeck's PhD thesis (Bonn 1995) [1], written as a teaching tool
for the cheminformatics lecture. Input follows the format of <b>LSD</b> (Nuzillard) [2].</p>

<h2>How LUCY searches</h2>
<ol>
<li><b>Fixed bonds.</b> Bonds that are known (<code>BOND</code>) and bonds from the HH COSY (<code>COSY</code>: H–C–C–H, the two
carbons are bonded) are put into the bond matrix first.</li>
<li><b>Interpreting HMBC.</b> An HMBC cross peak says: atom a is two or three bonds away from an H on atom b. LUCY tries both
interpretations of every signal: ²J means a and b are bonded directly; ³J means a third atom X lies in between, for every possible X.
If an atom would get too many bonds, the interpretation is rejected. This builds a decision tree.</li>
<li><b>Completion.</b> When all signals are interpreted, a depth-first search with backtracking fills the remaining cells of the lower
half of the matrix, column by column. At the end of each column the atom must have exactly its valence, otherwise the branch is cut.</li>
<li><b>Checks.</b> Connectivity, all correlations, ring sizes and neighbourhood conditions. Finally the double and triple bonds are
distributed over the sp² and sp atoms.</li>
</ol>
<p>Like MOL, the structure generator of 1995, WebLucy works on the skeleton of single bonds: an sp² atom has one bond less to give,
an sp atom two.</p>

<h2>What is better than in 1995</h2>
<ul>
<li>Duplicates are recognised by canonical SMILES. LUCY compared Morgan numbers without element and H count and therefore took
different compounds with the same skeleton for duplicates (example "C₄H₁₀O ethers").</li>
<li>An HMBC signal between the two highest-numbered carbons made MOL's search run past the end of its matrix; not here.</li>
<li>Multiple bonds are actually distributed. LUCY treated every bond, including every bond from an HMBC interpretation, as a
single bond and only lowered the valence of sp² atoms; it never checked that these could finally be paired into double bonds. So it
also reported impossible skeletons (in the thesis e.g. 24 instead of 8 solutions for acanthifolin).</li>
<li>Signals that are already satisfied are not interpreted again, and each partial matrix is completed only once (both optional).</li>
<li>Bredt's rule as in LSD.</li>
<li>Exceptions for long-range couplings as in LSD (<code>ELIM n b</code>): up to n correlations may run through more than three
bonds, at most b. They are not interpreted; only the finished structure is checked for whether the atoms really are that far
apart. A path length written in the HMBC line itself (such as <code>HMBC 6 8 2 4</code>), on the other hand, gives the paths
through two bridging atoms as interpretations of their own.</li>
</ul>
<p>For all teaching examples and ten datasets of the thesis WebLucy finds the same constitutions as LSD 3.5.</p>

<h2>Where WebLucy deliberately differs from LSD</h2>
<ul>
<li><b>Path lengths are taken as written.</b> <code>HMBC c h 2 4</code> always means two to four bonds in WebLucy. LSD allows
more than three bonds only if the file contains an <code>ELIM</code> command and otherwise silently counts only up to three.
WebLucy points such lines out when reading the file.</li>
<li><b>COSY beyond four bonds.</b> LSD counts a COSY correlation that may explicitly run through five or more bonds as one of
the <code>ELIM</code> exceptions; WebLucy does not.</li>
</ul>
<p>With such files WebLucy may therefore find more solutions than LSD. Apart from these cases the solution sets agree.</p>

<h2>Real datasets: the Ailsa benchmark</h2>
<p>“Ailsa benchmark (nmrXiv)” offers {benchCount} datasets of organic compounds from
<a href="https://nmrxiv.org" target="_blank" rel="noopener">nmrXiv</a>. Their LSD input was set up by the language-model agents
of <a href="https://github.com/steinbeck/ailsa" target="_blank" rel="noopener">Ailsa</a> while solving them blind; the files come
from the <a href="https://steinbeck.github.io/ailsa-benchmark/" target="_blank" rel="noopener">Ailsa benchmark explorer</a>
(CC BY 4.0). Included are the cases in which the published structure is among the solutions and WebLucy finds all solutions
within a few seconds. WebLucy shows the published structure only on request. Spectra and structures belong to the linked
nmrXiv records; work that uses the data should cite LSD and Ailsa.</p>

<h2>Supported LSD commands</h2>
<p><code>MULT</code>, <code>HSQC</code>/<code>HMQC</code>, <code>HMBC</code> (with path lengths and atom groups in parentheses),
<code>COSY</code>, <code>BOND</code>, <code>ELIM</code>, <code>SHIX</code>, <code>SHIH</code>, lists (<code>LIST</code>, <code>ELEM</code>,
<code>HETE</code>, <code>CARB</code>, <code>SP2</code>, <code>SP3</code>, <code>QUAT</code>, <code>CH</code>, <code>CH2</code>, <code>CH3</code>),
<code>PROP</code>, <code>BRUL</code> and ring filters (<code>DEFF … "Filters/ring3"</code> with <code>FEXP</code>).
Other substructure filters are reported and skipped.</p>

<h2>The bond matrix</h2>
<p>The "Bond matrix" view is the original WebLucy: from a molecular formula it builds the bond matrix and fills it bond by bond,
without spectroscopic data. It shows why duplicates must be recognised.</p>

<h2>References</h2>
<p>[1] C. Steinbeck, LUCY – A Program for Structure Elucidation from NMR Correlation Experiments,
<i>Angew. Chem. Int. Ed. Engl.</i> <b>1996</b>, 35, 1984–1986,
<a href="https://doi.org/10.1002/anie.199619841" target="_blank" rel="noopener">doi:10.1002/anie.199619841</a>.<br>
[2] J.-M. Nuzillard, G. Massiot, Logic for Structure Determination, <i>Tetrahedron</i> <b>1991</b>, 47, 3655–3664;
LSD: <a href="https://nuzillard.github.io/LSD/" target="_blank" rel="noopener">nuzillard.github.io/LSD</a>.<br>
[3] Structure drawing and canonical SMILES: <a href="https://www.rdkitjs.com/" target="_blank" rel="noopener">RDKit.js</a> (BSD license).<br>
For exhaustive structure generation from a formula: <a href="https://github.com/StructureGenerator/surge" target="_blank" rel="noopener">Surge</a>.</p>
`]
    });

    const views = ['lucy', 'matrix', 'about'];
    const mounted = {};

    function parseHash() {
        const h = (location.hash || '').replace(/^#/, '');
        const [view, ...rest] = h.split('/');
        const arg = rest.join('/');   // e.g. "alpha-pinen" or "benchmark/CASE99"
        return { view: views.includes(view) ? view : 'lucy', arg: arg ? decodeURIComponent(arg) : null };
    }

    function show(view, arg) {
        views.forEach(v => {
            document.getElementById('view-' + v).hidden = v !== view;
            const tab = document.querySelector(`.tabs [data-view="${v}"]`);
            if (tab) tab.setAttribute('aria-selected', String(v === view));
        });
        if (!mounted[view]) {
            mounted[view] = true;
            const el = document.getElementById('view-' + view);
            if (view === 'lucy' && root.LucyUI) root.LucyUI.mount(el, arg);
            if (view === 'matrix' && root.Explorer) root.Explorer.mount(el);
            if (view === 'about') renderAbout();
        } else if (view === 'lucy' && arg && root.LucyUI) {
            const cur = (root.LucyUI.state.name || '').replace(/\.lsd$/, '');
            if (cur !== arg) root.LucyUI.loadExample(arg + '.lsd');
        }
    }

    function renderAbout() {
        const meta = document.querySelector('meta[name="weblucy-version"]');
        const v = meta ? `<p class="hint">Version ${meta.content} (${meta.dataset.date}) · <a href="https://github.com/steinbeck/weblucy/blob/main/CHANGELOG.md" target="_blank" rel="noopener">CHANGELOG</a></p>` : '';
        const n = root.LucyUI && root.LucyUI.state.benchIndex.length;
        document.getElementById('view-about').innerHTML = I18N.t('about.html').replace('</h1>', '</h1>' + v)
            .replace(/\{benchCount\}/g, n ? String(n) : (I18N.lang === 'de' ? 'über hundert' : 'more than a hundred'));
    }

    let started = false;
    function init() {
        if (started) return;
        started = true;
        document.documentElement.lang = I18N.lang;
        I18N.apply();
        // the logo leads to the front page; a language given in the link is kept
        const home = document.getElementById('home-link');
        if (home) {
            const lang = new URLSearchParams(location.search).get('lang');
            home.href = './' + (lang ? '?lang=' + encodeURIComponent(lang) : '');
        }
        const toggle = document.getElementById('lang-toggle');
        const label = () => { toggle.textContent = I18N.lang === 'de' ? 'EN' : 'DE'; };
        label();
        toggle.addEventListener('click', () => { I18N.setLang(I18N.lang === 'de' ? 'en' : 'de'); label(); });
        I18N.onChange(() => { if (mounted.about) renderAbout(); });
        document.querySelectorAll('.tabs [data-view]').forEach(b => b.addEventListener('click', () => {
            const v = b.dataset.view;
            if (location.hash.replace(/^#/, '').split('/')[0] !== v) location.hash = v;
            else show(v);
        }));
        window.addEventListener('hashchange', () => { const r = parseHash(); show(r.view, r.arg); });
        const r = parseHash();
        show(r.view, r.arg);
    }

    if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init);
    else init();
})(this);
