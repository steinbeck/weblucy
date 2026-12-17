#!/usr/bin/env python3
"""Import datasets of the Ailsa benchmark (https://github.com/steinbeck/ailsa-benchmark, CC BY 4.0)
as WebLucy examples.

For every benchmark case whose solver runs contain the published structure, the LSD input file of
that run is copied to examples/benchmark/<CASE>.lsd with a short English header (source, licence),
and examples/benchmark/index.json lists the cases with their published structure, so that the user
interface can reveal it on request.

Usage:
    tools/import-benchmark.py <clone of ailsa-benchmark> <results.jsonl> [--max-seconds 10]

results.jsonl holds one line per case from a WebLucy run over the extracted files (fields: id, ms,
timedOut, capped, solutions, smiles, error); only cases that WebLucy solves completely within
--max-seconds and whose solutions contain the published structure are imported.
"""
import argparse
import json
import re
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
OUT = Path(__file__).resolve().parent.parent / "examples" / "benchmark"


def flat(smiles):
    """Canonical SMILES without stereochemistry (WebLucy works on constitutions)."""
    m = Chem.MolFromSmiles(smiles or "")
    return Chem.MolToSmiles(m, isomericSmiles=False) if m else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("bench", type=Path)
    ap.add_argument("results", type=Path)
    ap.add_argument("--max-seconds", type=float, default=10.0)
    args = ap.parse_args()

    cases = {c["id"]: c for c in json.load(open(args.bench / "data" / "cases.json"))}
    results = {}
    for line in open(args.results):
        if line.strip():
            r = json.loads(line)
            results[r["id"]] = r

    OUT.mkdir(parents=True, exist_ok=True)
    for old in OUT.glob("CASE*.lsd"):
        old.unlink()
    index = []
    skipped = {"error": 0, "slow": 0, "capped": 0, "truth missing": 0}
    for f in sorted((args.bench / "data" / "case").glob("CASE*.json"), key=lambda p: int(p.stem[4:])):
        d = json.load(open(f))
        cid = d["id"]
        c = cases.get(cid, {})
        t = d.get("truth") or {}
        run = next((r for r in d["runs"] if r["id"] == t.get("run")), None)
        if not (t.get("lsd") and run and run.get("lsd")):
            continue
        res = results.get(cid)
        if not res or res.get("error"):
            skipped["error"] += 1
            continue
        if res.get("timedOut") or res.get("ms", 1e9) > args.max_seconds * 1000:
            skipped["slow"] += 1
            continue
        if res.get("capped"):
            skipped["capped"] += 1
            continue
        truth = flat(c.get("smiles"))
        distinct = []
        for s in res.get("smiles", []):
            k = flat(s)
            if k and k not in distinct:
                distinct.append(k)
        if truth not in distinct:
            skipped["truth missing"] += 1
            continue
        text = re.sub(r"; === CONSTRAINT INVENTORY.*?; === END CONSTRAINT INVENTORY ===\n?", "", run["lsd"], flags=re.S)
        study = c.get("nmrxiv_study") or ""
        header = [
            f"; Ailsa benchmark, dataset {cid}, {c.get('formula')}",
            f"; NMR data: nmrXiv study {study} (https://nmrxiv.org/{study}); licence of the record applies.",
            f"; LSD input written by the Ailsa agents (run {run['id']}); from the Ailsa benchmark explorer,",
            "; https://steinbeck.github.io/ailsa-benchmark/ (CC BY 4.0). Please cite LSD and Ailsa.",
            f"; WebLucy finds {len(distinct)} constitution(s); the published structure is among them.",
            ";",
        ]
        (OUT / f"{cid}.lsd").write_text("\n".join(header) + "\n" + text)
        index.append({
            "id": cid,
            "formula": c.get("formula"),
            "heavy": c.get("heavy"),
            "name": c.get("name"),
            "smiles": c.get("smiles"),
            "study": study,
            "hmbc": run.get("hmbc"),
            "cosy": run.get("cosy"),
            "elim": run.get("elim"),
            "solutions": len(distinct),
            "ms": res.get("ms"),
            "ailsa": c.get("outcome"),
        })
    json.dump(index, open(OUT / "index.json", "w"), indent=1, ensure_ascii=False)
    print(f"{len(index)} datasets imported to {OUT}; skipped: {skipped}")


if __name__ == "__main__":
    main()
