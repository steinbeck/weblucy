/**
 * WebLucy: minimal two-language support: English by default, German for German browsers,
 * with ?lang=de|en or the toggle in the top bar.
 * Strings are registered as {key: [german, english]}; elements carry data-i18n attributes.
 */
(function (root) {
    'use strict';
    const dict = { de: {}, en: {} };
    const listeners = [];

    function initialLang() {
        try {
            const fromUrl = new URLSearchParams(location.search).get('lang');
            if (fromUrl === 'de' || fromUrl === 'en') return fromUrl;
            const stored = localStorage.getItem('weblucy.lang');
            if (stored === 'de' || stored === 'en') return stored;
        } catch (e) { /* storage blocked */ }
        // English is the default; German for browsers set to German (or ?lang=de, or the toggle)
        const langs = (navigator.languages && navigator.languages.length ? navigator.languages : [navigator.language || 'en'])
            .map(l => String(l).toLowerCase());
        return langs[0] && langs[0].startsWith('de') ? 'de' : 'en';
    }

    let lang = initialLang();

    function add(table) {
        for (const key of Object.keys(table)) {
            dict.de[key] = table[key][0];
            dict.en[key] = table[key][1];
        }
    }

    function t(key, params) {
        let s = dict[lang][key];
        if (s === undefined) s = dict.en[key];
        if (s === undefined) s = dict.de[key];
        if (s === undefined) return key;
        if (params) s = s.replace(/\{(\w+)\}/g, (m, p) => (params[p] !== undefined ? params[p] : m));
        return s;
    }

    function apply(rootEl) {
        const scope = rootEl || document;
        scope.querySelectorAll('[data-i18n]').forEach(el => { el.textContent = t(el.dataset.i18n); });
        scope.querySelectorAll('[data-i18n-html]').forEach(el => { el.innerHTML = t(el.dataset.i18nHtml); });
        scope.querySelectorAll('[data-i18n-title]').forEach(el => { el.title = t(el.dataset.i18nTitle); });
        scope.querySelectorAll('[data-i18n-placeholder]').forEach(el => { el.placeholder = t(el.dataset.i18nPlaceholder); });
        scope.querySelectorAll('[data-i18n-aria]').forEach(el => { el.setAttribute('aria-label', t(el.dataset.i18nAria)); });
    }

    function setLang(l) {
        if (l !== 'de' && l !== 'en') return;
        lang = l;
        try { localStorage.setItem('weblucy.lang', l); } catch (e) { /* storage blocked */ }
        document.documentElement.lang = l;
        apply();
        listeners.forEach(f => f(l));
    }

    /** Format a number with the decimal separator of the current language. */
    function num(x, digits) {
        if (x === undefined || x === null || isNaN(x)) return '';
        return Number(x).toLocaleString(lang === 'de' ? 'de-DE' : 'en-US', {
            minimumFractionDigits: digits || 0, maximumFractionDigits: digits === undefined ? 2 : digits
        });
    }

    root.I18N = {
        add, t, apply, setLang, num,
        onChange: (f) => listeners.push(f),
        get lang() { return lang; }
    };
})(this);
