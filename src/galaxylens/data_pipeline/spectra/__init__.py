"""Spectroscopy data pipeline: SDSS single-fibre spectra -> sigma and [M/H].

The package holds the part that is specific to *this project's* data: reading standard SDSS
files, applying the mask, and turning a spectrum into the two numbers the dynamical models
consume.  The fitting methods themselves come from the external spectroscopy capability layer
(``SPECTROSCOPY_ROOT``), which is the authority for thresholds, zero points and grid choices.

Public API::

    from galaxylens.data_pipeline.spectra import read_sdss_spec, measure_lens

    spec = read_sdss_spec("J0841+3824_sdss.fits")
    row = measure_lens(spec)
    row["sigma_tot"], row["mh"], row["verdict"]

Failures never become numbers: ``measure_lens`` returns ``ok=False`` and a ``reason`` when the
mask leaves too few pixels or when the index fit fails its chi2 gate.

See ``examples/spectra_lens_sigma.py`` for a command-line driver over a directory of spectra.
"""
from __future__ import annotations

from ._capability import capability_root, grid_path, load_capability, provider
from .measure import (CHI2_PER_INDEX_MAX, DEFAULT_AGE_STRIDE, R_SDSS, VELSCALE, assess,
                     build_templates, measure_lens, measure_population, measure_sigma)
from .sdss import BAD_MASK_BITS, SdssSpectrum, read_sdss_spec

__all__ = [
    "BAD_MASK_BITS", "CHI2_PER_INDEX_MAX", "DEFAULT_AGE_STRIDE", "R_SDSS", "SdssSpectrum",
    "VELSCALE", "assess", "build_templates", "capability_root", "grid_path", "load_capability",
    "measure_lens", "measure_population", "measure_sigma", "provider", "read_sdss_spec",
]
