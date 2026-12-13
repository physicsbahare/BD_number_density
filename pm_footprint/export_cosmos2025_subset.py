#!/usr/bin/env python3
"""Export requested COSMOS2025 FITS catalog rows without modifying the catalog.

Example: python pm_footprint/export_cosmos2025_subset.py --catalog master.fits
    --ids 123 456 --output subset.csv
Use --catalog with multiple files for separately distributed LePhare tables.
Native values, units and missing-value sentinels are preserved; NaN/masked cells
are blank. Array columns are expanded into numbered scalar columns.
"""
import argparse
import csv
import json
import re
from pathlib import Path

import numpy as np
from astropy.io import fits

BANDS = ("f115w", "f150w", "f277w", "f444w", "f770w")
META = ("ra", "dec", "type", "warn_flag", "flag_star", "flag_blend",
        "radius_sersic", "radius_sersic_err", "err_radius_sersic")
Z_PATTERN = re.compile(r"^(?:z(?:final|phot|_phot|best|_best|med|_med|median|_median|mode|_mode|ml|_ml|min|_min|max|_max|pdf|_pdf|spec|_spec|_lephare)(?:_.*)?|z|(?:lephare|lp)_(?:z.*|type|class)|(?:type|class)_lephare|(?:chi2|chi)_?(?:gal|star|qso)(?:_.*)?)$")
def wanted(name):
    n = name.lower()
    tokens = re.split(r"[_-]", n)
    return (n in META or bool(Z_PATTERN.fullmatch(n))
            or ("flux" in tokens and any(b in tokens for b in BANDS)
                and not any(t in tokens for t in ("pred", "predicted", "synthetic", "template"))))

def scalar(v):
    if np.ma.is_masked(v):
        return ""
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, bytes):
        return v.decode("utf-8", errors="replace").strip()
    if isinstance(v, float) and not np.isfinite(v):
        return ""
    return v

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--catalog", nargs="+", type=Path, required=True)
    p.add_argument("--ids", nargs="+", type=int, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--aligned-hdus", action="store_true",
                   help="Allow ID-less extensions with the same row count as the first ID table in the SAME master file. Only use for documented row-aligned catalogs.")
    a = p.parse_args()
    ids = list(dict.fromkeys(a.ids))
    rows = {i: {"id": i} for i in ids}
    fields = ["id"]
    provenance = {}
    found = set()
    warnings = []
    for path in a.catalog:
        with fits.open(path, memmap=True) as hdus:
            tables = [(j, h) for j, h in enumerate(hdus)
                      if isinstance(h, (fits.BinTableHDU, fits.TableHDU)) and h.data is not None]
            ref = None
            for j, h in tables:
                names = {n.lower(): n for n in h.columns.names}
                idcol = next((names[k] for k in ("id", "id_cosmos2025", "cosmos2025_id") if k in names), None)
                if idcol:
                    values = np.asarray(h.data[idcol])
                    indices = {}
                    for idx in np.flatnonzero(np.isin(values, ids)):
                        ident = int(values[idx])
                        if ident in indices:
                            raise ValueError(f"Duplicate ID {ident} in {path}, HDU {j}")
                        indices[ident] = int(idx)
                    ref = (len(values), indices)
                    break
            for j, h in tables:
                names = {n.lower(): n for n in h.columns.names}
                selected = [n for n in h.columns.names if wanted(n)]
                if not selected:
                    continue
                idcol = next((names[k] for k in ("id", "id_cosmos2025", "cosmos2025_id") if k in names), None)
                if idcol:
                    values = np.asarray(h.data[idcol])
                    indices = {}
                    for idx in np.flatnonzero(np.isin(values, ids)):
                        ident = int(values[idx])
                        if ident in indices:
                            raise ValueError(f"Duplicate ID {ident} in {path}, HDU {j}")
                        indices[ident] = int(idx)
                elif a.aligned_hdus and ref and len(h.data) == ref[0]:
                    indices = ref[1]
                    warnings.append(f"{path.name} HDU {j}: explicit row-alignment assumption")
                else:
                    warnings.append(f"Skipped {path.name} HDU {j}: no source ID; selected columns: {selected}")
                    continue
                found.update(indices)
                for col in selected:
                    name = col.lower()
                    if not indices:
                        continue
                    unit = h.columns[col].unit
                    vals = h.data[col]
                    example = np.asarray(vals[next(iter(indices.values()))])
                    size = example.size if example.ndim else 1
                    is_array = example.ndim > 0
                    for k in range(size):
                        base = f"{name}_{k+1}" if is_array else name
                        key = base
                        if key in provenance:
                            key = f"{base}__{path.stem}_hdu{j}"
                            suffix = 2
                            while key in provenance:
                                key = f"{base}__{path.stem}_hdu{j}_{suffix}"
                                suffix += 1
                        fields.append(key)
                        provenance[key] = {"file": path.name, "hdu": j,
                                           "extension": h.name, "column": col,
                                           "unit": unit, "array_index": k if is_array else None}
                        for ident, idx in indices.items():
                            value = vals[idx]
                            if is_array:
                                flat = np.asanyarray(value).ravel()
                                value = flat[k] if k < len(flat) else np.nan
                            rows[ident][key] = scalar(value)
    missing = sorted(set(ids) - found)
    if missing:
        raise SystemExit(f"Missing IDs: {missing}. No output written; verify catalog/version.")
    if not all(rows[i].get("ra", "") != "" and rows[i].get("dec", "") != "" for i in ids):
        raise SystemExit("RA/Dec not found for all IDs. Verify primary photometry table.")
    for b in BANDS:
        flux = [f for f, src in provenance.items() if b in src["column"].lower().split("_") and "flux" in src["column"].lower().split("_") and not any(t in src["column"].lower().split("_") for t in ("err", "error", "unc", "sigma"))]
        err = [f for f, src in provenance.items() if b in src["column"].lower().split("_") and "flux" in src["column"].lower().split("_") and any(t in src["column"].lower().split("_") for t in ("err", "error", "unc", "sigma"))]
        if not flux or not err:
            warnings.append(f"{b}: flux or error columns not found")
        if b != "f770w" and (not flux or not err):
            raise SystemExit(f"Required NIRCam band {b}: flux/error columns not found. Verify catalog schema.")
    for name in META[:7]:
        if name not in fields:
            warnings.append(f"Optional field not found: {name}")
    if not any(Z_PATTERN.fullmatch(src["column"].lower()) and src["column"].lower().startswith(("z", "lp_z", "lephare_z")) for src in provenance.values()):
        warnings.append("No recognized photometric redshift field; check LePhare extension.")
    a.output.parent.mkdir(parents=True, exist_ok=True)
    with a.output.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows[i] for i in ids)
    receipt = a.output.with_suffix(".columns.json")
    receipt.write_text(json.dumps({"rows": len(ids), "columns": provenance,
                                  "warnings": warnings,
                                  "notes": "Native catalog units and finite sentinel values retained. Blank means nonfinite/masked or unavailable. Array suffixes are 1-based, provenance indices 0-based."},
                                 indent=2), encoding="utf-8")
    print(f"Wrote {len(ids)} rows, {len(fields)} columns: {a.output}")
    print(f"Column provenance: {receipt}")
    for w in warnings:
        print("WARNING:", w)

if __name__ == "__main__":
    main()
