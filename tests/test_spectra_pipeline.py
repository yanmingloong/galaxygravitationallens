"""Regression tests for ``data_pipeline.spectra`` (SDSS single-fibre sigma + [M/H]).

The data-driven tests are opt-in: they need a real SDSS spectrum and the spectroscopy
capability layer, neither of which belongs in this repository.

    export GALAXYLENS_TEST_SPECTRA=/path/to/sdss_spectra   # contains J0841+3824_sdss.fits
    export SPECTROSCOPY_ROOT=/path/to/ResearchProjects/Spectroscopy
    pytest tests/test_spectra_pipeline.py -v
"""
import os

import numpy as np
import pytest

from galaxylens.data_pipeline.spectra import (BAD_MASK_BITS, CHI2_PER_INDEX_MAX, capability_root,
                                              grid_path, measure_lens, measure_population,
                                              measure_sigma, read_sdss_spec)

SPEC_DIR = os.environ.get("GALAXYLENS_TEST_SPECTRA", "")
CAP_ROOT = os.environ.get("SPECTROSCOPY_ROOT", "")
J0841 = os.path.join(SPEC_DIR, "J0841+3824_sdss.fits")

needs_data = pytest.mark.skipif(
    not (SPEC_DIR and CAP_ROOT and os.path.isfile(J0841)),
    reason="set GALAXYLENS_TEST_SPECTRA (with J0841+3824_sdss.fits) and SPECTROSCOPY_ROOT",
)


def test_bad_mask_bits_are_the_documented_flags():
    """Bits 1..64 (no plug / bad trace / flat / arc / no sky / redmonster / boss)."""
    assert BAD_MASK_BITS == 0b1111111


def test_capability_root_fails_loudly_without_config(monkeypatch):
    """A missing capability layer must raise, not silently produce numbers."""
    monkeypatch.delenv("SPECTROSCOPY_ROOT", raising=False)
    with pytest.raises(RuntimeError, match="SPECTROSCOPY_ROOT"):
        capability_root(None)


def test_capability_root_rejects_wrong_directory(tmp_path):
    with pytest.raises(RuntimeError, match="02_scripts"):
        capability_root(str(tmp_path))


def test_chi2_gate_is_stated():
    """The gate value is a stated constant, not a magic number inside the fit."""
    assert 20.0 <= CHI2_PER_INDEX_MAX <= 100.0


@needs_data
def test_grid_is_present():
    path = grid_path(CAP_ROOT)
    assert os.path.isfile(path) and os.path.getsize(path) > 1e7


@needs_data
def test_reader_units_and_mask():
    spec = read_sdss_spec(J0841)
    assert spec.z > 0.01
    # air wavelengths, optical range, nothing absurd
    assert 3500.0 < np.nanmin(spec.wave) and np.nanmax(spec.wave) < 10000.0
    assert 0.5 < spec.clean_fraction < 1.0
    assert spec.rest_coverage()[1] > 5000.0
    assert spec.snr_in_band() > 5.0


@needs_data
def test_sigma_regression_j0841():
    """Total dispersion must reproduce the value quoted against the literature (+3.9% of 216)."""
    spec = read_sdss_spec(J0841)
    fit = measure_sigma(spec)
    assert fit["ok"], fit.get("reason")
    assert abs(fit["sigma_tot"] - 224.0) < 4.0
    assert fit["sigma_tot"] > fit["sigma_intr"]        # LSF was subtracted
    assert 0.5 < fit["chi2"] < 2.0


@needs_data
def test_metallicity_regression_j0841():
    spec = read_sdss_spec(J0841)
    row = measure_lens(spec)
    assert row["ok"], row["reason"]
    assert abs(row["mh"] - 0.14) < 0.03                # matches the sample-layer run (+0.14)
    assert row["mh_route"] == "lick_index"
    assert row["chi2_index"] / 8 < CHI2_PER_INDEX_MAX
    assert np.isfinite(row["sigma_tot"])


@needs_data
def test_failed_measurement_returns_nan_not_a_number():
    """A spectrum with the blue half masked must not yield a metallicity."""
    spec = read_sdss_spec(J0841)
    masked = spec.__class__(**{**spec.__dict__,
                               "good": spec.good & (spec.rest_wave > 5200.0)})
    row = measure_lens(masked)
    assert not row["ok"]
    assert np.isnan(row["mh"]) and np.isnan(row["sigma_tot"])
    assert row["reason"], "a failed measurement must say why"


@needs_data
def test_index_coverage_gate_blocks_metallicity():
    """Without the blue bandpasses the index route cannot run: NaN plus a coverage reason."""
    spec = read_sdss_spec(J0841)
    masked = spec.__class__(**{**spec.__dict__,
                               "good": spec.good & (spec.rest_wave > 4700.0)})
    pop = measure_population(masked, sigma_tot=224.0)
    assert not pop["idx_ok"]
    assert np.isnan(pop["mh"])
    assert "coverage" in pop["reason"]
