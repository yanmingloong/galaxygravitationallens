#!/usr/bin/env python
"""Measure sigma and [M/H] for a directory of lens spectra (SDSS ``spec-*.fits``).

The implementation lives in ``galaxylens.data_pipeline.spectra``; this script is only a
command-line driver, so there is exactly one copy of the method.

* ``sigma``  -- full-spectrum pPXF, **total** dispersion (same footing as SDSS ``VDISP``).
  Validated on 11 SWELLS disk lenses: median +2.2%, scatter 6.4%, rank correlation +0.81.
* ``[M/H]``  -- Lick indices measured at the object's own dispersion, zero point +0.03 dex,
  scatter 0.19.  The capability layer falls back to full-spectrum fitting (+0.19 dex) when
  S/N < 10, and the CSV records which route was used.
* ``<alpha/Fe>`` is **not** reported: unconstrained on single SDSS spectra at S/N 10-30.

Failures never become numbers: a spectrum whose index chi2 is 50x the healthy value, or one
whose mask leaves too few pixels, appears with NaN and a reason.

Requirements
------------
* ``SPECTROSCOPY_ROOT`` pointing at the spectroscopy capability layer checkout
* ``ppxf`` (``pip install galaxylens[spectra]``)

Usage
-----
    export SPECTROSCOPY_ROOT=/path/to/ResearchProjects/Spectroscopy
    python spectra_lens_sigma.py --raw /path/to/sdss_spectra --outdir out/ --limit 3
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys

import numpy as np

from galaxylens.data_pipeline.spectra import (DEFAULT_AGE_STRIDE, load_capability, measure_lens,
                                              provider, read_sdss_spec)


def _fmt(value, spec):
    """NaN prints as 'n/a' so a failed measurement is never mistaken for a number."""
    try:
        if value is None or not np.isfinite(value):
            return "  n/a"
        return spec % value
    except (TypeError, ValueError):
        return "  n/a"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw", required=True, help="directory with SDSS spec-*.fits (recursive)")
    ap.add_argument("--outdir", default="out_spectra_lens")
    ap.add_argument("--limit", type=int, default=0, help="first N spectra only (0 = all)")
    ap.add_argument("--age-stride", type=int, default=DEFAULT_AGE_STRIDE)
    ap.add_argument("--spec-root", default=None, help="capability-layer root (or SPECTROSCOPY_ROOT)")
    args = ap.parse_args(argv)

    cap = load_capability(args.spec_root)
    prov = provider(cap)
    ages = np.asarray(prov.ages, dtype=float)[::args.age_stride]

    files = sorted(glob.glob(os.path.join(args.raw, "**", "*_sdss.fits"), recursive=True))
    if not files:
        files = sorted(glob.glob(os.path.join(args.raw, "**", "spec-*.fits"), recursive=True))
    if args.limit:
        files = files[:args.limit]
    if not files:
        raise SystemExit("no SDSS spectra found (*_sdss.fits or spec-*.fits)")

    n_tpl = ages.size * np.asarray(prov.zm).size * np.asarray(prov.afe).size
    print("capability layer: %s\ntemplates: %d (age stride %d); spectra: %d"
          % (cap.root, n_tpl, args.age_stride, len(files)))

    rows = []
    for path in files:
        spec = read_sdss_spec(path, cap=cap)
        row = measure_lens(spec, cap=cap, prov=prov, ages=ages)
        rows.append(row)
        print("  %-16s z=%.4f S/N=%4.1f VDISP %3.0f -> sigma_tot %s (intr %s) | [M/H] %s (%s, "
              "chi2_idx %s)%s"
              % (row["name"], row["z"], row["snr"], row["vdisp_sdss"],
                 _fmt(row["sigma_tot"], "%5.0f"), _fmt(row["sigma_intr"], "%5.0f"),
                 _fmt(row["mh"], "%+.2f"), row["mh_route"], _fmt(row["chi2_index"], "%.0f"),
                 ("  <- " + row["reason"]) if row["reason"] else ""))

    if not rows:
        raise SystemExit("no spectrum could be measured")
    os.makedirs(args.outdir, exist_ok=True)
    out_csv = os.path.join(args.outdir, "lens_sigma_mh.csv")
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    with open(os.path.join(args.outdir, "run.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(capability_root=cap.root, grid=cap.grid, n_rows=len(rows),
                       age_stride=args.age_stride, n_templates=int(n_tpl),
                       note="sigma is the total dispersion (matches VDISP); [M/H] route and "
                            "zero point come from the capability layer; alpha is reference only"),
                  fh, indent=2, ensure_ascii=False)
    n_ok = sum(1 for r in rows if r["ok"])
    print("\nwrote %s (%d rows, %d with both sigma and [M/H])" % (out_csv, len(rows), n_ok))
    return 0


if __name__ == "__main__":
    sys.exit(main())
