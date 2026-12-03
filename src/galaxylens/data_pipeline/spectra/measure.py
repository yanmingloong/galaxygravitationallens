"""sigma and [M/H] from single-fibre galaxy spectra, using the capability layer's methods.

Two numbers, two routes -- neither invented here:

``sigma``
    Full-spectrum pPXF on a log-lambda grid, quoted as the **total** dispersion so it sits on
    the same footing as the SDSS ``VDISP`` value.  Validated on 11 SWELLS disk lenses against
    the literature: median +2.2%, scatter 6.4%, rank correlation +0.81.

``[M/H]``
    Lick indices (air bandpasses, linear sideband continua) measured on the data and on every
    library template **broadened to the object's own total dispersion**, so both sides are
    compared at the same resolution.  Zero point +0.03 dex, scatter 0.19, when the 4211-5363 A
    bandpasses are covered and S/N >= 10; otherwise the capability layer's route falls back to
    full-spectrum fitting and its +0.19 dex zero point must be quoted as a caveat.

``<alpha/Fe>`` is **not** reported.  On single SDSS spectra at S/N 10-30 it is unconstrained
(both the full-spectrum and the index route were tested; the value lands on a grid endpoint).
It is returned as ``alpha_reference`` for bookkeeping only.

A measurement that fails its data-quality gate returns ``ok=False`` with a reason and no
number: a spectrum whose index chi2 is 50x the healthy value must not produce a metallicity.
"""
from __future__ import annotations

import numpy as np

from ._capability import load_capability, provider
from .sdss import SdssSpectrum

C_KMS = 299792.458
VELSCALE = 20.0        # km/s per pixel of the log-lambda grid
R_SDSS = 2000.0        # SDSS Legacy resolving power

#: Beyond this chi2-per-index the spectrum matches no template; quote nothing.
CHI2_PER_INDEX_MAX = 50.0
#: Healthy range observed on 40 SDSS spectra with 8 indices (see the capability layer's M4 report).
CHI2_PER_INDEX_HEALTHY = (6.0, 19.0)
#: Minimum number of usable pixels before pPXF is attempted.
MIN_GOODPIX = 2000

DEFAULT_AGE_STRIDE = 2   # 53 ages -> 27 templates per (Z, alpha) cell


def _resample_loglam(spec: SdssSpectrum):
    """Put the observed spectrum on a rest-frame log-lambda grid of constant velocity step."""
    rest = spec.rest_wave
    order = np.argsort(rest)
    ln_obs = np.log(rest[order])
    flux, ivar = spec.flux[order], spec.ivar[order]
    good = spec.good[order]

    ln_grid = np.arange(ln_obs.min(), ln_obs.max(), VELSCALE / C_KMS)
    f = np.interp(ln_grid, ln_obs, flux)
    iv = np.interp(ln_grid, ln_obs, ivar)
    g = np.interp(ln_grid, ln_obs, good.astype(float)) > 0.999

    pos = iv > 0
    f = np.where(pos, f, 0.0)
    err = np.where(pos, 1.0 / np.sqrt(np.where(pos, iv, 1.0)), 1e10)
    return ln_grid, f, err, g & pos


def build_templates(prov, wave_grid, ages) -> np.ndarray:
    """Library templates resampled onto ``wave_grid``, shape (npix, n_templates).

    Only continuum shape matters for pPXF's multiplicative polynomials, so each template is
    normalised by its median to keep the design matrix well-scaled.
    """
    zm_all = np.asarray(prov.zm, dtype=float)
    afe_all = np.asarray(prov.afe, dtype=float)
    wave = np.asarray(prov.wave, dtype=float)
    out = []
    for afe in afe_all:
        for zz in zm_all:
            for age in ages:
                f = np.interp(wave_grid, wave, prov.flux(age, zz, afe, wave))
                out.append(f / np.median(f))
    return np.array(out, dtype=float).T


def measure_sigma(spec: SdssSpectrum, cap=None, prov=None, ages=None,
                  velscale: float = VELSCALE) -> dict:
    """Fit the LOSVD with pPXF and return the total and LSF-corrected dispersion.

    Returns a dict with ``ok``; when ``ok`` is False only ``reason`` is meaningful.
    """
    cap = cap or load_capability()
    prov = prov or provider(cap)
    ages = np.asarray(prov.ages if ages is None else ages, dtype=float)

    try:
        from ppxf.ppxf import ppxf
    except ImportError as exc:                                  # pragma: no cover
        return dict(ok=False, reason="ppxf not installed (%s)" % exc)

    ln_grid, flux, err, good = _resample_loglam(spec)
    wave_rest = np.exp(ln_grid)
    zm_all = np.asarray(prov.zm, dtype=float)
    afe_all = np.asarray(prov.afe, dtype=float)

    tpl = build_templates(prov, wave_rest, ages)

    # keep goodpixels away from the ends: the template convolution needs room
    half = int(np.ceil(6.0 * 600.0 / velscale)) + 2
    gp = np.nonzero(good)[0]
    gp = gp[(gp >= half) & (gp < ln_grid.size - half)]
    if gp.size < MIN_GOODPIX:
        return dict(ok=False, reason="too few good pixels after masking (%d < %d)"
                                    % (gp.size, MIN_GOODPIX))

    sol0 = [0.0, float(max(spec.vdisp, 80.0))]
    result = ppxf(tpl, flux, err, velscale, sol0, quiet=True, moments=2, degree=6,
                  mdegree=-1, goodpixels=gp,
                  bounds=[[-1500.0, 1500.0], [10.0, 700.0]],
                  reg_dim=(afe_all.size, zm_all.size, ages.size), reg_ord=2, regul=0.0)
    sigma_tot = float(result.sol[1])
    s_lsf = float(cap.sigma_lsf_kms(R_SDSS))
    return dict(ok=True, sigma_tot=sigma_tot,
                sigma_intr=float(np.sqrt(max(sigma_tot ** 2 - s_lsf ** 2, 0.0))),
                sigma_lsf=s_lsf, v=float(result.sol[0]), chi2=float(result.chi2),
                n_good=int(gp.size), wave_rest=wave_rest, goodpixels=gp)


def measure_population(spec: SdssSpectrum, sigma_tot: float, cap=None, prov=None,
                       ages=None, n_draws: int = 20) -> dict:
    """Metallicity from Lick indices, with the data-quality gate applied.

    Both the data indices and the template indices are measured at the object's total
    dispersion, so no polynomial sigma correction is needed (that correction carries its own
    systematic, see the capability layer's R3 plan section 32).
    """
    cap = cap or load_capability()
    prov = prov or provider(cap)
    ages = np.asarray(prov.ages if ages is None else ages, dtype=float)
    lick = cap.lick
    names = lick.ALPHA_SET

    good = spec.good
    wave, flux, ivar = spec.wave[good], spec.flux[good], spec.ivar[good]
    err = np.where(ivar > 0, 1.0 / np.sqrt(np.where(ivar > 0, ivar, 1.0)), 0.0)

    try:
        values = lick.measure(wave, flux, names, z=spec.z)
    except ValueError as exc:
        return dict(idx_ok=False, reason="coverage: %s" % exc, mh=np.nan)

    # per-index uncertainty from n_draws noise realisations: ONE measure call per draw, so
    # every index in a draw sees the same noise realisation (calling measure once per index
    # would consume 8 different draws and understate the covariance).
    rng = np.random.default_rng(7)
    draws = []
    for _ in range(n_draws):
        try:
            mid = lick.measure(wave, flux + rng.normal(0.0, err), names, z=spec.z)
        except ValueError:
            continue
        draws.append([mid[n] for n in names])
    if len(draws) < 5:
        return dict(idx_ok=False, reason="index errors not measurable (%d draws)" % len(draws),
                    mh=np.nan)
    err_idx = np.maximum(np.asarray(draws).std(axis=0), 1e-4)

    s_lib = float(cap.sigma_lib_kms(np.array([5000.0]), "miles")[0])
    kernel = None
    if sigma_tot ** 2 > s_lib ** 2:
        kernel = cap.gaussian_losvd(np.sqrt(sigma_tot ** 2 - s_lib ** 2), dv_kms=2.0)

    rows, labels = [], []
    zm_all = np.asarray(prov.zm, dtype=float)
    afe_all = np.asarray(prov.afe, dtype=float)
    for afe in afe_all:
        for zz in zm_all:
            for age in ages:
                f = prov.flux(age, zz, afe, prov.wave)
                if kernel is not None:
                    f = cap.convolve_velocity(f, kernel[0], kernel[1], prov.wave)
                mid = lick.measure(prov.wave, f, names)
                rows.append([mid[n] for n in names])
                labels.append((float(age), float(zz), float(afe)))
    grid, labels = np.array(rows, dtype=float).T, np.array(labels, dtype=float)

    data = np.array([values[n] for n in names], dtype=float)
    chi2 = (((grid - data[:, None]) / err_idx[:, None]) ** 2).sum(axis=0)
    best = int(np.argmin(chi2))
    weights = np.exp(-0.5 * (chi2 - chi2[best]))
    weights /= weights.sum()

    chi2_per_index = float(chi2[best]) / len(names)
    ok = chi2_per_index <= CHI2_PER_INDEX_MAX
    lo, hi = CHI2_PER_INDEX_HEALTHY
    return dict(idx_ok=ok, chi2=float(chi2[best]), chi2_per_index=chi2_per_index,
                mh=float((weights * labels[:, 1]).sum()) if ok else float("nan"),
                mh_map=float(labels[best, 1]),
                alpha_reference=float((weights * labels[:, 2]).sum()) if ok else float("nan"),
                mgb=float(values["Mgb5177"]), fe5270=float(values["Fe5270"]),
                mgfe=float(lick.mgfe_prime(values)),
                indices=values, index_err=dict(zip(names, err_idx.tolist())),
                reason="" if ok else "chi2/index=%.0f, healthy range %.0f-%.0f"
                                    % (chi2_per_index, lo, hi))


def assess(spec: SdssSpectrum, cap=None) -> dict:
    """Run the capability layer's gate and return the verdict plus the [M/H] route.

    The gate is fed the **clean-pixel** coverage, not the wavelength range of the array, because
    SDSS flags whole chunks (``NOSKY`` in particular) that must not enter a fit.  On single-fibre
    SDSS spectra of lens galaxies that usually means the red end is masked, so ``verdict`` is
    ``not_usable`` for a *full* analysis (the gate requires rest-frame 3850-7300 A, i.e. H-alpha).
    That verdict says nothing about sigma or [M/H]: they are read off the 3400-5500 A range and
    are reported through ``ok`` / ``mh_route`` / ``chi2_*``.  Read ``verdict`` as "can I do the
    full analysis", and ``ok`` as "did these two numbers pass their own gates".
    """
    cap = cap or load_capability()
    lo, hi = spec.coverage()          # observed frame: applicability de-redshifts internally
    snr = spec.snr_in_band()
    result = cap.applicability(R=R_SDSS, wave_min=lo, wave_max=hi, snr=snr,
                               sigma_obs_kms=max(spec.vdisp, 1.0), redshift=spec.z,
                               target_class="early_type", real_data=True)
    result["snr"] = snr
    result["wave_lo"], result["wave_hi"] = lo, hi
    result["rest_lo"], result["rest_hi"] = lo / (1.0 + spec.z), hi / (1.0 + spec.z)
    return result


def measure_lens(spec: SdssSpectrum, cap=None, prov=None, ages=None) -> dict:
    """One row of the lens table: sigma, [M/H], the gate verdict and the reasons.

    Failures never become numbers: ``sigma`` / ``mh`` are NaN and ``reason`` says why.
    """
    cap = cap or load_capability()
    prov = prov or provider(cap)
    ages = np.asarray(prov.ages if ages is None else ages, dtype=float)

    gate = assess(spec, cap=cap)
    sigma = measure_sigma(spec, cap=cap, prov=prov, ages=ages)
    row = dict(name=spec.name, z=round(spec.z, 5), snr=round(gate["snr"], 1),
               vdisp_sdss=round(spec.vdisp, 1), verdict=gate["verdict"],
               gate_blocker="; ".join(gate.get("blockers", [])),
               mh_route=gate["routes"]["[M/H]"]["route"],
               mh_zero_point=gate["routes"]["[M/H]"]["bias"],
               clean_fraction=round(spec.clean_fraction, 3),
               sigma_tot=float("nan"), sigma_intr=float("nan"), chi2_pPXF=float("nan"),
               mh=float("nan"), mh_map=float("nan"), alpha_reference=float("nan"),
               chi2_index=float("nan"), mgb=float("nan"), fe5270=float("nan"),
               mgfe=float("nan"),
               ok=False, reason="")
    if not sigma["ok"]:
        row["reason"] = "sigma: %s" % sigma["reason"]
        return row
    row.update(sigma_tot=round(sigma["sigma_tot"], 1), sigma_intr=round(sigma["sigma_intr"], 1),
               sigma_v=round(sigma["v"], 1), chi2_pPXF=round(sigma["chi2"], 3))

    pop = measure_population(spec, sigma["sigma_tot"], cap=cap, prov=prov, ages=ages)
    row["chi2_index"] = round(float(pop["chi2"]), 1) if "chi2" in pop else float("nan")
    if pop["idx_ok"]:
        row.update(mh=round(pop["mh"], 2), mh_map=round(pop["mh_map"], 2),
                   alpha_reference=round(pop["alpha_reference"], 2),
                   mgb=round(pop["mgb"], 2), fe5270=round(pop["fe5270"], 2),
                   mgfe=round(pop["mgfe"], 2), ok=True)
        if gate["routes"]["[M/H]"]["route"] != "lick_index":
            row["reason"] = "[M/H] via %s (zero point %+.2f)" % (
                gate["routes"]["[M/H]"]["route"], gate["routes"]["[M/H]"]["bias"])
    else:
        row["reason"] = "[M/H]: %s" % pop.get("reason", "index fit failed")
    return row
