"""Read standard SDSS single-fibre spectra (``spec-*.fits``) into a masked, air-wavelength form.

Conventions that matter downstream (all of them cost a factor of 1+z or 83 km/s when wrong):

* SDSS is **vacuum** wavelength from DR9 onwards; Lick bandpasses and the SSP libraries are
  **air**.  We convert once, here, with ``cap.to_air``.
* The mask is a bit field.  Bits ``1|2|4|8|16|32|64`` (no plug / bad trace / bad flat / bad arc /
  no sky / redmonster / boss) mark pixels that must not enter a fit.  ``ivar <= 0`` is bad too.
* ``VDISP`` is the **total** dispersion the SDSS pipeline measured; comparing our own total
  dispersion against it keeps the two numbers on the same footing.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from ._capability import load_capability

#: SDSS spMask bits that disqualify a pixel.
BAD_MASK_BITS = 1 | 2 | 4 | 8 | 16 | 32 | 64


@dataclass(frozen=True)
class SdssSpectrum:
    """One galaxy spectrum, already de-masked and converted to air wavelengths."""

    name: str
    path: str
    wave: np.ndarray          # air wavelength, observed frame [A]
    flux: np.ndarray
    ivar: np.ndarray
    good: np.ndarray          # boolean, same length as wave
    z: float
    vdisp: float              # SDSS VDISP [km/s], total dispersion
    obj_class: str = ""       # SDSS CLASS (GALAXY / QSO / STAR)
    snr_meta: float = np.nan  # SN_MEDIAN_ALL from the SPECOBJ HDU

    @property
    def clean_fraction(self) -> float:
        return float(self.good.mean())

    @property
    def rest_wave(self) -> np.ndarray:
        return self.wave / (1.0 + self.z)

    def snr_in_band(self, lo: float = 4000.0, hi: float = 5000.0) -> float:
        """Median S/N per pixel in a rest-frame window (0.0 when the window is not covered)."""
        rest = self.rest_wave
        sel = self.good & (rest >= lo) & (rest <= hi)
        if sel.sum() < 50:
            return 0.0
        return float(np.median(self.flux[sel] * np.sqrt(self.ivar[sel])))

    def coverage(self) -> tuple[float, float]:
        """Observed-frame range covered by clean pixels.

        ``applicability()`` takes **observed** wavelengths and divides by (1+z) itself, so the
        gate must be fed from here, not from ``rest_coverage()``.
        """
        if not self.good.any():
            return (np.nan, np.nan)
        wave = self.wave[self.good]
        return (float(wave.min()), float(wave.max()))

    def rest_coverage(self) -> tuple[float, float]:
        """Rest-frame range actually covered by clean pixels."""
        if not self.good.any():
            return (np.nan, np.nan)
        rest = self.rest_wave[self.good]
        return (float(rest.min()), float(rest.max()))


def name_from_path(path: str) -> str:
    """``.../J0841+3824_sdss.fits`` and ``.../spec-0266-...fits`` both give a usable label."""
    base = path.rsplit("/", 1)[-1]
    for suffix in ("_sdss.fits", ".fits", ".fits.gz"):
        if base.endswith(suffix):
            return base[: -len(suffix)]
    return base


def read_sdss_spec(path: str, cap=None) -> SdssSpectrum:
    """Read one ``spec-*.fits`` file (HDU1 COADD + HDU2 SPECOBJ).

    Raises ``ValueError`` when the file is not an SDSS single-fibre spectrum rather than
    guessing at an alternative layout.
    """
    from astropy.io import fits

    cap = cap or load_capability()
    with fits.open(path) as hdul:
        if len(hdul) < 3:
            raise ValueError("%s: expected >=3 HDUs (COADD + SPECOBJ), got %d" % (path, len(hdul)))
        coadd, specobj = hdul[1].data, hdul[2].data
        for col in ("flux", "ivar", "and_mask", "loglam"):
            if col not in coadd.names:
                raise ValueError("%s: COADD HDU lacks %r (not a single-fibre SDSS spectrum)"
                                 % (path, col))
        flux = np.asarray(coadd["flux"], dtype=float)
        ivar = np.asarray(coadd["ivar"], dtype=float)
        and_mask = np.asarray(coadd["and_mask"], dtype=int)
        loglam = np.asarray(coadd["loglam"], dtype=float)
        z = float(specobj["Z"][0])
        vdisp = float(specobj["VDISP"][0])
        obj_class = str(specobj["CLASS"][0]) if "CLASS" in specobj.names else ""
        snr_meta = float(specobj["SN_MEDIAN_ALL"][0]) if "SN_MEDIAN_ALL" in specobj.names else np.nan

    wave = cap.to_air(10.0 ** loglam)
    good = ((and_mask & BAD_MASK_BITS) == 0) & (ivar > 0) & np.isfinite(flux)
    return SdssSpectrum(name=name_from_path(path), path=path, wave=wave, flux=flux, ivar=ivar,
                        good=good, z=z, vdisp=vdisp, obj_class=obj_class, snr_meta=snr_meta)
