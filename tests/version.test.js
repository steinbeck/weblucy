// The version in index.html must be the same everywhere (top bar, meta tag, ?v= of all assets)
// and have an entry in CHANGELOG.md.
'use strict';
const test = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');

test('version is consistent in index.html and CHANGELOG.md', () => {
    const html = fs.readFileSync(path.join(__dirname, '..', 'index.html'), 'utf8');
    const v = /name="weblucy-version" content="([^"]+)"/.exec(html)[1];
    assert.match(v, /^\d+\.\d+\.\d+$/);
    assert.match(html, new RegExp(`id="app-version"[^>]*>${v.replace(/\./g, '\\.')}<`));
    const assets = [...html.matchAll(/(?:src|href)="((?:js|css|vendor)\/[^"]+)"/g)].map(m => m[1]);
    assert.ok(assets.length >= 9);
    for (const a of assets) assert.ok(a.endsWith(`?v=${v}`), `${a} lacks ?v=${v}`);
    const log = fs.readFileSync(path.join(__dirname, '..', 'CHANGELOG.md'), 'utf8');
    assert.match(log, new RegExp(`^## ${v.replace(/\./g, '\\.')} \\(`, 'm'));
});
