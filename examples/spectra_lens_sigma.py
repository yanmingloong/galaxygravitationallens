#!/usr/bin/env python
"""Measure sigma and [M/H] for the lens sample from SDSS single-fibre spectra.

This is an **example**, not part of the installed package.  It demonstrates how to call
the spectroscopy capability layer (a separate research project) and turn its verdicts
into the two numbers this project actually needs for dynamical modelling.

Two routes are used, and neither is re-invented here:

* **sigma** -- full-spectrum pPXF, quoted as the *total* dispersion so it is on the same
  footing as the SDSS ``VDISP`` value (see the capability layer's M4 report, section 8).
  Validated on 11 SWELLS disk lenses against the literature: median +2.2%, scatter 6.4%,
  rank correlation +0.81.
* **[M/H]** -- Lick indices, zero point +0.03 dex, scatter 0.19.  The capability layer
  decides the route (`population_route`): indices when the 4211-5363 A rest-frame
  bandpasses are covered and S/N >= 10, otherwise full-spectrum with its +0.19 zero point
  stated as a caveat.

``<alpha/Fe>`` is deliberately **not** reported: on single SDSS spectra at S/N 10-30 it is
not constrained (see the M4 report).  The column is kept as a reference only.

Requirements
------------
* the capability layer checked out somewhere, exposed via ``--spec-root`` or
  ``SPECTROSCOPY_ROOT``; it needs ``ppxf``, ``astropy``, ``numpy``
* input spectra: standard SDSS ``spec-*.fits`` files (HDU1 COADD + HDU2 SPECOBJ)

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

C_KMS = 299792.458
VELSCALE = 20.0
R_SDSS = 2000.0


def load_capability(spec_root):
    """Import the capability layer from an explicit root (no hard-coded machine paths)."""
    if not spec_root:
        spec_root = os.environ.get("SPECTROSCOPY_ROOT", "")
    if not spec_root or not os.path.isdir(spec_root):
        raise SystemExit("capability-layer path required: --spec-root or SPECTROSCOPY_ROOT")
    scripts = os.path.join(spec_root, "02_scripts")
    sys.path.insert(0, scripts)
    sys.path.insert(0, os.path.join(scripts, "galaxy"))
    from common import lick                                        # noqa: F401
    from common.capability import applicability, sigma_lsf_kms      # noqa: F401
    from common.resolution import to_air, sigma_lib_kms             # noqa: F401
    from galaxy.mock_spec import convolve_velocity, gaussian_losvd  # noqa: F401
    from ssp_providers import get_provider                          # noqa: F401
    grid = os.path.join(spec_root, "01_data", "ssplib", "grids", "miles_basti_ch.npz")
    return dict(lick=lick, applicability=applicability, sigma_lsf_kms=sigma_lsf_kms,
                to_air=to_air, sigma_lib_kms=sigma_lib_kms,
                convolve_velocity=convolve_velocity, gaussian_losvd=gaussian_losvd,
                get_provider=get_provider, grid=grid)


def read_sdss_spec(path, cap):
    from astropy.io import fits
    with fits.open(path) as h:
        d, sp = h[1].data, h[2].data
        z, vdisp = float(sp["Z"][0]), float(sp["VDISP"][0])
        cls, snr_meta = str(sp["CLASS"][0]), float(sp["SN_MEDIAN_ALL"][0])
        flux = np.asarray(d["flux"], float)
        ivar = np.asarray(d["ivar"], float)
        and_mask = np.asarray(d["and_mask"], int)
        loglam = np.asarray(d["loglam"], float)
    wave = cap["to_air"](10.0 ** loglam)          # SDSS is vacuum from DR9 onwards
    good = ((and_mask & (1 | 2 | 4 | 8 | 16 | 32 | 64)) == 0) & (ivar > 0) & np.isfinite(flux)
    return dict(wave=wave, flux=flux, ivar=ivar, good=good, z=z, vdisp=vdisp,
                cls=cls, snr_meta=snr_meta)


def snr_in_band(d, lo=4000.0, hi=5000.0):
    m = d["good"] & (d["wave"] / (1 + d["z"]) >= lo) & (d["wave"] / (1 + d["z"]) <= hi)
    return float(np.median(d["flux"][m] * np.sqrt(d["ivar"][m]))) if m.sum() > 50 else 0.0


def fit_sigma(d, cap, prov, ages):
    from ppxf.ppxf import ppxf
    ln_rest = np.log(d["wave"]) - np.log1p(d["z"])
    order = np.argsort(ln_rest)
    ln_rest, fl, iv = ln_rest[order], d["flux"][order], d["ivar"][order]
    gp_src = d["good"][order]
    ln_grid = np.arange(ln_rest.min(), ln_rest.max(), VELSCALE / C_KMS)
    flux = np.interp(ln_grid, ln_rest, fl)
    ivar = np.interp(ln_grid, ln_rest, iv)
    goodmask = np.interp(ln_grid, ln_rest, gp_src.astype(float)) > 0.999
    pos = ivar > 0
    err = np.where(pos, 1.0 / np.sqrt(np.where(pos, ivar, 1.0)), 1e10)
    flux = np.where(pos, flux, 0.0)
    goodmask &= pos

    wave_rest = np.exp(ln_grid)
    zm_all = np.asarray(prov.zm, float)
    afe_all = np.asarray(prov.afe, float)
    tpl = []
    for afe in afe_all:
        for zz in zm_all:
            for ag in ages:
                f = np.interp(wave_rest, prov.wave, prov.flux(ag, zz, afe, prov.wave))
                tpl.append(f / np.median(f))
    tpl = np.array(tpl).T

    half = int(np.ceil(6.0 * 600.0 / VELSCALE)) + 2
    gp = np.nonzero(goodmask)[0]
    gp = gp[(gp >= half) & (gp < ln_grid.size - half)]
    if gp.size < 2000:
        return dict(ok=False, reason="too few goodpixels (%d)" % gp.size)
    pp = ppxf(tpl, flux, err, VELSCALE, [0.0, max(d["vdisp"], 80.0)], quiet=True,
              moments=2, degree=6, mdegree=-1, goodpixels=gp,
              bounds=[[-1500.0, 1500.0], [10.0, 700.0]],
              reg_dim=(afe_all.size, zm_all.size, ages.size), reg_ord=2, regul=0.0)
    s_tot = float(pp.sol[1])
    s_int = float(np.sqrt(max(s_tot ** 2 - cap["sigma_lsf_kms"](R_SDSS) ** 2, 0.0)))
    return dict(ok=True, sigma_tot=s_tot, sigma_intr=s_int, v=float(pp.sol[0]),
                chi2=float(pp.chi2), n_good=int(gp.size))


def measure_pop(d, cap, prov, ages, sigma_tot):
    lick = cap["lick"]
    good = d["good"]
    w, f = d["wave"][good], d["flux"][good]
    iv = d["ivar"][good]
    try:
        val = lick.measure(w, f, lick.ALPHA_SET, z=d["z"])
    except ValueError as exc:
        return dict(idx_ok=False, idx_reason="coverage: %s" % exc)
    v = np.array([val[n] for n in lick.ALPHA_SET])
    err = np.where(iv > 0, 1.0 / np.sqrt(np.where(iv > 0, iv, 1.0)), 0.0)
    rng = np.random.default_rng(7)
    draws = np.array([[dd[n] for n in lick.ALPHA_SET] for dd in
                      (lick.measure(w, f + rng.normal(0.0, err), lick.ALPHA_SET, z=d["z"])
                       for _ in range(20))])
    ev = np.maximum(draws.std(axis=0), 1e-4)

    s_lib = float(cap["sigma_lib_kms"](np.array([5000.0]), "miles")[0])
    kern = None
    if sigma_tot ** 2 > s_lib ** 2:
        kern = cap["gaussian_losvd"](np.sqrt(sigma_tot ** 2 - s_lib ** 2), dv_kms=2.0)
    rows, labels = [], []
    zm_all, afe_all = np.asarray(prov.zm, float), np.asarray(prov.afe, float)
    for afe in afe_all:
        for zz in zm_all:
            for ag in ages:
                f2 = prov.flux(ag, zz, afe, prov.wave)
                if kern is not None:
                    f2 = cap["convolve_velocity"](f2, kern[0], kern[1], prov.wave)
                mid = lick.measure(prov.wave, f2, lick.ALPHA_SET)
                rows.append([mid[n] for n in lick.ALPHA_SET])
                labels.append((float(ag), float(zz), float(afe)))
    grid, labels = np.array(rows).T, np.array(labels)
    chi2 = (((grid - v[:, None]) / ev[:, None]) ** 2).sum(axis=0)
    k = int(np.argmin(chi2))
    wts = np.exp(-0.5 * (chi2 - chi2[k]))
    wts /= wts.sum()
    # data-quality gate: a healthy 8-index fit sits at chi2 = 6-19; beyond 50 per index the
    # spectrum does not match any template and the value must not be quoted.
    chi2_per_idx = float(chi2[k]) / len(lick.ALPHA_SET)
    ok = chi2_per_idx <= 50.0
    return dict(idx_ok=ok, mh_avg=float((wts * labels[:, 1]).sum()) if ok else np.nan,
                mh_map=float(labels[k, 1]), afe_avg=float((wts * labels[:, 2]).sum()),
                chi2_idx=float(chi2[k]), mgb=float(val["Mgb5177"]),
                fe5270=float(val["Fe5270"]),
                idx_reason="" if ok else "chi2/index=%.0f (healthy 6-19)" % chi2_per_idx)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--spec-root", default=None, help="capability-layer root (or SPECTROSCOPY_ROOT)")
    ap.add_argument("--raw", required=True, help="directory with SDSS spec-*.fits (searched recursively)")
    ap.add_argument("--outdir", default="out_spectra_lens")
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--age-stride", type=int, default=2)
    args = ap.parse_args(argv)

    cap = load_capability(args.spec_root)
    prov = cap["get_provider"]("grid", cap["grid"])
    ages = prov.ages[::args.age_stride]
    files = sorted(glob.glob(os.path.join(args.raw, "**", "*_sdss.fits"), recursive=True))
    if not files:
        files = sorted(glob.glob(os.path.join(args.raw, "**", "spec-*.fits"), recursive=True))
    if args.limit:
        files = files[:args.limit]
    if not files:
        raise SystemExit("no SDSS spectra found (*_sdss.fits or spec-*.fits)")
    os.makedirs(args.outdir, exist_ok=True)
    print("templates: %d (age stride %d); spectra: %d"
          % (ages.size * np.asarray(prov.zm).size * np.asarray(prov.afe).size,
             args.age_stride, len(files)))

    rows = []
    for path in files:
        name = os.path.basename(path).replace("_sdss.fits", "").replace(".fits", "")
        d = read_sdss_spec(path, cap)
        snr = snr_in_band(d)
        app = cap["applicability"](R=R_SDSS, wave_min=d["wave"][0], wave_max=d["wave"][-1],
                                   snr=snr, sigma_obs_kms=max(d["vdisp"], 1.0), redshift=d["z"],
                                   target_class="early_type", real_data=True)
        route = app["routes"]["[M/H]"]["route"]
        fit = fit_sigma(d, cap, prov, ages)
        if not fit["ok"]:
            print("  %-16s fit failed: %s" % (name, fit["reason"]))
            continue
        pop = measure_pop(d, cap, prov, ages, fit["sigma_tot"])
        mh = pop.get("mh_avg", np.nan) if pop.get("idx_ok") else np.nan
        rows.append(dict(name=name, z=round(d["z"], 5), snr=round(snr, 1),
                         vdisp_sdss=round(d["vdisp"], 1),
                         sigma_tot=round(fit["sigma_tot"], 1),
                         sigma_intr=round(fit["sigma_intr"], 1),
                         chi2=round(fit["chi2"], 3), verdict=app["verdict"],
                         mh_route=route if pop.get("idx_ok") else "index_failed",
                         mh=round(mh, 2) if np.isfinite(mh) else "",
                         mh_zero_point=app["routes"]["[M/H]"]["bias"],
                         chi2_idx=round(pop.get("chi2_idx", np.nan), 1) if "chi2_idx" in pop else "",
                         idx_note=pop.get("idx_reason", ""),
                         afe_reference_only=round(pop.get("afe_avg", np.nan), 2)
                         if pop.get("idx_ok") else ""))
        print("  %-16s z=%.4f S/N=%4.1f VDISP %3.0f -> sigma_tot %3.0f (intr %3.0f) | "
              "[M/H] %s (%s) | chi2 %.2f" %
              (name, d["z"], snr, d["vdisp"], fit["sigma_tot"], fit["sigma_intr"],
               ("%+.2f" % mh) if np.isfinite(mh) else "n/a", rows[-1]["mh_route"], fit["chi2"]))

    path = os.path.join(args.outdir, "lens_sigma_mh.csv")
    with open(path, "w", encoding="utf-8", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        wr.writeheader()
        for r in rows:
            wr.writerow(r)
    json.dump(dict(spec_root=os.path.abspath(args.spec_root or os.environ.get("SPECTROSCOPY_ROOT", "")),
                   grid=cap["grid"], velscale=VELSCALE, age_stride=args.age_stride,
                   R=R_SDSS, n_rows=len(rows),
                   note="sigma is the TOTAL dispersion (same footing as VDISP); [M/H] route "
                        "and zero point come from the capability layer; alpha is reference only"),
              open(os.path.join(args.outdir, "run.json"), "w"), indent=2, ensure_ascii=False)
    print("\nwrote %s (%d rows)" % (path, len(rows)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
