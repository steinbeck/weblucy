/**
 * WebLucy: structure drawing and canonical SMILES with RDKit.js, locally in the browser.
 * No remote service is involved; vendor/rdkit holds the library (BSD license).
 */
(function (root) {
    'use strict';
    let RD = null;
    let loading = null;

    /** Load RDKit once; resolves to the module or rejects when WebAssembly cannot be loaded. */
    function load() {
        if (loading) return loading;
        // RDKit_minimal.js defines the global initRDKitModule (Emscripten factory)
        const factory = root.initRDKitModule || root.initRDKit;
        if (typeof factory !== 'function') {
            loading = Promise.reject(new Error('RDKit_minimal.js not loaded'));
            return loading;
        }
        loading = factory({ locateFile: () => 'vendor/rdkit/RDKit_minimal.wasm' }).then(m => {
            RD = m;
            try { RD.prefer_coordgen(true); } catch (e) { /* older RDKit */ }
            return RD;
        });
        return loading;
    }

    function withMol(smiles, f) {
        if (!RD) return null;
        let m = null;
        try {
            m = RD.get_mol(smiles);
            if (!m || !m.is_valid()) return null;
            return f(m);
        } catch (e) {
            return null;
        } finally {
            if (m) m.delete();
        }
    }

    /** Canonical SMILES, or null if RDKit is not ready or cannot read the input. */
    function canonical(smiles) {
        return withMol(smiles, m => m.get_smiles());
    }

    const DRAW_DEFAULTS = {
        clearBackground: false,
        bondLineWidth: 1.6,
        annotationFontScale: 0.6,
        padding: 0.08,
        addStereoAnnotation: false
    };

    function svgFromSmiles(smiles, opts) {
        const o = Object.assign({ width: 260, height: 220 }, DRAW_DEFAULTS, opts || {});
        return withMol(smiles, m => m.get_svg_with_highlights(JSON.stringify(o)));
    }

    /**
     * Draw a structure given as atoms [{sym, h, charge, id}] and bonds [[i, j, order]].
     * With opts.numbers the atoms carry their LSD numbers as notes, as in LUCY's drawings.
     */
    function structureSvg(atoms, bonds, opts) {
        const o = opts || {};
        const { smiles, order } = root.LucyCore.toSmilesOrdered(atoms, bonds);
        let input = smiles;
        if (o.numbers) {
            const notes = order.map((ai, pos) => `${pos}.atomNote.${atoms[ai].id}`).join(':');
            input = `${smiles} |atomProp:${notes}|`;
        }
        const drawOpts = Object.assign({}, o);
        delete drawOpts.numbers;
        return svgFromSmiles(input, drawOpts);
    }

    root.Depict = {
        load,
        isReady: () => !!RD,
        canonical,
        svgFromSmiles,
        structureSvg
    };
})(this);
