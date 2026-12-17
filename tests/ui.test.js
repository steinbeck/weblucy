// Headless test of the page with jsdom. Skipped when jsdom is not installed
// (install it outside the repo and point NODE_PATH to it, e.g. `npm i --prefix /tmp/x jsdom`).
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

let JSDOM = null;
try { ({ JSDOM } = require('jsdom')); } catch (e) { /* optional */ }

const REPO = path.join(__dirname, '..');
const sleep = (ms) => new Promise(r => setTimeout(r, ms));

async function page(hash) {
    const html = fs.readFileSync(path.join(REPO, 'index.html'), 'utf8').replace(/<script[^>]*><\/script>/g, '');
    const dom = new JSDOM(html, { url: 'https://example.org/weblucy/?lang=de' + (hash || ''), runScripts: 'outside-only', pretendToBeVisual: true });
    const w = dom.window;
    w.fetch = (url) => {
        const file = path.join(REPO, url);
        if (!fs.existsSync(file)) return Promise.resolve({ ok: false, status: 404 });
        const body = fs.readFileSync(file, 'utf8');
        return Promise.resolve({ ok: true, text: () => Promise.resolve(body), json: () => Promise.resolve(JSON.parse(body)) });
    };
    const initRDKit = require(path.join(REPO, 'vendor/rdkit/RDKit_minimal.js'));
    w.initRDKitModule = () => initRDKit();
    const errors = [];
    w.addEventListener('error', e => errors.push(e.message));
    for (const f of ['js/i18n.js', 'js/lucy-core.js', 'js/depict.js', 'js/explorer.js', 'js/lucy-ui.js', 'js/app.js']) {
        w.eval(fs.readFileSync(path.join(REPO, f), 'utf8'));
    }
    w.document.dispatchEvent(new w.Event('DOMContentLoaded'));
    await sleep(50);
    return { w, $: (s) => w.document.querySelector(s), $$: (s) => w.document.querySelectorAll(s), errors };
}

test('LUCY view: load, step, run all, edit HMBC', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { w, $, $$, errors } = await page('#lucy/butan-2-ol');
    await sleep(400);
    assert.match($('.facts').textContent, /C₄H₁₀O/);
    for (let i = 0; i < 6; i++) $('#run-step').click();
    assert.ok($$('.tree .sig').length === 10);
    assert.ok($('.tree .sig.current'));
    $('#run-all').click();
    await sleep(800);
    assert.match($('.run-message').textContent, /1 Lösungen, davon 1 verschiedene/);
    assert.equal($$('.card svg').length, 1);
    $('[data-dtab="hmbc"]').click();
    $$('#hmbc-grid td.on')[0].click();
    await sleep(20);
    assert.equal(w.LucyUI.state.ds.hmbc.length, 9);
    assert.deepEqual(errors, []);
});

test('LUCY view: 4J trap reports no solution', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { $, errors } = await page('#lucy/essigester-4j-falle');
    await sleep(400);
    $('#run-next').click();
    await sleep(500);
    assert.match($('.run-message').textContent, /keine Lösung/);
    assert.deepEqual(errors, []);
});

test('views switch by hash and language toggles', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { w, $, errors } = await page('#about');
    assert.equal($('#view-about h1').textContent, 'WebLucy');
    $('#lang-toggle').click();
    assert.equal($('.tabs [data-view="matrix"]').textContent, 'Bond matrix');
    w.location.hash = 'matrix';
    await sleep(50);
    assert.equal($('#view-matrix').hidden, false);
    assert.ok($('#view-matrix').children.length > 0, 'bond matrix view rendered');
    assert.deepEqual(errors, []);
});

test('LUCY view: a found solution shows its double bond in the bond matrix', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { w, $, $$, errors } = await page('#lucy/alpha-pinen');
    await sleep(400);
    let guard = 0;
    while (!/Lösung 1 gefunden/.test($('.run-message').textContent) && guard++ < 20000) $('#run-step').click();
    assert.match($('.run-message').textContent, /Mehrfachbindungen.*1=2/);
    const multi = [...$$('#run-matrix td.multi')].map(td => td.textContent);
    assert.deepEqual(multi, ['2']);
    $('#run-step').click();
    assert.equal($$('#run-matrix td.multi').length, 0, 'overlay ends when the search moves on');
    assert.deepEqual(errors, []);
});

test('LUCY view: the bond matrix lists the H count of every atom at the right', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { $, $$, errors } = await page('#lucy/alpha-pinen');
    await sleep(400);
    assert.equal($('#run-matrix th.hcol').textContent, 'H');
    assert.deepEqual([...$$('#run-matrix td.hcount')].map(td => td.textContent), ['0', '1', '1', '1', '0', '2', '2', '3', '3', '3']);
    assert.deepEqual(errors, []);
});

test('LUCY view: saturated end atoms cut HMBC 3 9 in pinene without trying', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { $, errors } = await page('#lucy/alpha-pinen-wenige-hmbc');
    await sleep(400);
    let guard = 0;
    while (!/HMBC 3 9: Atom 3 \(CH\) und Atom 9 \(CH₃\) sind schon gesättigt/.test($('.run-message').textContent) && guard++ < 5000) $('#run-step').click();
    assert.match($('.run-message').textContent, /Zweig wird gestrichen/);
    assert.deepEqual(errors, []);
});

test('LUCY view: polycarpol steps most-constrained-first and finds the next solution quickly', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { w, $, errors } = await page('#lucy/lucy1995-polycarpol');
    await sleep(600);
    assert.equal(w.LucyUI.state.stepOrder, 'dynamic');
    $('#run-step'); $('#run-step').click(); $('#run-step').click();
    assert.match($('.run-message').textContent, /Als Nächstes Signal|schon erfüllt|Start/);
    const t0 = Date.now();
    $('#run-next').click();
    while (!/Lösung 1 gefunden/.test($('.run-message').textContent) && Date.now() - t0 < 20000) await sleep(50);
    assert.match($('.run-message').textContent, /Lösung 1 gefunden/);
    assert.ok(Date.now() - t0 < 20000);
    assert.deepEqual(errors, []);
});

test('English is the default language; German with ?lang=de', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const html = fs.readFileSync(path.join(REPO, 'index.html'), 'utf8').replace(/<script[^>]*><\/script>/g, '');
    for (const [query, expected] of [['', 'Bond matrix'], ['?lang=de', 'Bindungsmatrix']]) {
        const dom = new JSDOM(html, { url: 'https://example.org/weblucy/' + query + '#about', runScripts: 'outside-only' });
        const w = dom.window;
        w.fetch = () => Promise.reject(new Error('offline'));
        w.initRDKitModule = () => new Promise(() => {});
        for (const f of ['js/i18n.js', 'js/lucy-core.js', 'js/depict.js', 'js/explorer.js', 'js/lucy-ui.js', 'js/app.js']) {
            w.eval(fs.readFileSync(path.join(REPO, f), 'utf8'));
        }
        w.document.dispatchEvent(new w.Event('DOMContentLoaded'));
        await sleep(30);
        assert.equal(w.document.querySelector('.tabs [data-view="matrix"]').textContent, expected, query || 'default');
    }
});

test('the logo links to the front page and keeps ?lang', { skip: !JSDOM && 'jsdom not installed' }, async () => {
    const { $ } = await page('#lucy/butan-2-ol');
    assert.equal($('#home-link').getAttribute('href'), './?lang=de');
    assert.equal($('#home-link').textContent, 'WebLucy');
});

test('Ailsa benchmark dataset: load, solve, reveal the published structure', { skip: (!JSDOM && 'jsdom not installed') || (!fs.existsSync(path.join(REPO, 'examples/benchmark/index.json')) && 'no benchmark data') }, async () => {
    const index = JSON.parse(fs.readFileSync(path.join(REPO, 'examples/benchmark/index.json'), 'utf8'));
    const pick = index.filter(b => b.ms < 300).sort((a, b) => a.solutions - b.solutions)[0];
    const { w, $, $$, errors } = await page('#lucy/benchmark/' + pick.id);
    await sleep(800);
    assert.equal(w.LucyUI.state.bench.id, pick.id);
    assert.ok($('#lucy-bench'), 'benchmark select present');
    $('#run-all').click();
    const t0 = Date.now();
    while (!/Fertig/.test($('.run-message').textContent) && Date.now() - t0 < 20000) await sleep(50);
    assert.equal(w.LucyUI.state.groups.size, pick.solutions);
    $('[data-act="reveal"]').click();
    assert.equal($$('.card.published .pub-badge').length, 1, 'published structure marked once in the gallery');
    assert.deepEqual(errors, []);
});
