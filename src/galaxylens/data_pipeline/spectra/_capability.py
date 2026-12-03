"""Bridge to the external spectroscopy capability layer.

The fitting methods (pPXF setup, Lick index definitions, resolution conventions, capability
thresholds, SSP grids) live in a **separate research project**, not in this package.  This
module is the single place that knows how to import it, so that a change on that side only
breaks one file here.

Point ``SPECTROSCOPY_ROOT`` (or pass ``root=``) at that checkout; nothing is hard-coded.
"""
from __future__ import annotations

import functools
import os
import sys
from typing import Any
from types import SimpleNamespace

ENV_ROOT = "SPECTROSCOPY_ROOT"

#: Sub-paths inside the capability layer that this module depends on.
_SCRIPTS = "02_scripts"
_GRID = os.path.join("01_data", "ssplib", "grids", "miles_basti_ch.npz")


def capability_root(root: str | None = None) -> str:
    """Resolve the capability-layer checkout, or raise with an actionable message."""
    root = root or os.environ.get(ENV_ROOT, "")
    if not root:
        raise RuntimeError(
            "spectroscopy capability layer not configured: set SPECTROSCOPY_ROOT "
            "or pass root=... (expected layout: <root>/02_scripts, <root>/01_data/ssplib/grids)"
        )
    root = os.path.abspath(os.path.expanduser(root))
    if not os.path.isdir(os.path.join(root, _SCRIPTS)):
        raise RuntimeError("%s does not look like the capability layer (missing 02_scripts/)" % root)
    return root


def grid_path(root: str | None = None) -> str:
    """SSP grid shipped by the capability layer (E-MILES/MILES-BaSTI, solar-scaled)."""
    path = os.path.join(capability_root(root), _GRID)
    if not os.path.isfile(path):
        raise RuntimeError("SSP grid not built: %s (see the capability layer's build_ssp_grid)" % path)
    return path


@functools.lru_cache(maxsize=4)
def load_capability(root: str | None = None) -> SimpleNamespace:
    """Import the capability layer's helpers and return them as one namespace.

    Imported lazily (and cached) because it drags in the whole fitting stack.  The names
    mirror the upstream modules: ``lick``, ``applicability``, ``population_route``,
    ``sigma_lsf_kms``, ``sigma_lib_kms``, ``to_air``, ``gaussian_losvd``,
    ``convolve_velocity``, ``get_provider``.
    """
    root = capability_root(root)
    scripts = os.path.join(root, _SCRIPTS)
    for path in (scripts, os.path.join(scripts, "galaxy")):
        if path not in sys.path:
            sys.path.insert(0, path)

    from common import lick  # type: ignore[import-not-found]  # noqa: PLC0415
    from common.capability import applicability, population_route, sigma_lsf_kms  # type: ignore[import-not-found]  # noqa: PLC0415
    from common.resolution import sigma_lib_kms, to_air  # type: ignore[import-not-found]  # noqa: PLC0415
    from galaxy.mock_spec import convolve_velocity, gaussian_losvd  # type: ignore[import-not-found]  # noqa: PLC0415
    from galaxy.ssp_providers import get_provider  # type: ignore[import-not-found]  # noqa: PLC0415

    return SimpleNamespace(root=root, grid=grid_path(root), lick=lick,
                           applicability=applicability, population_route=population_route,
                           sigma_lsf_kms=sigma_lsf_kms, sigma_lib_kms=sigma_lib_kms,
                           to_air=to_air, gaussian_losvd=gaussian_losvd,
                           convolve_velocity=convolve_velocity, get_provider=get_provider)


def provider(cap: SimpleNamespace, name: str = "grid") -> Any:
    """SSP provider (``cap.grid``) with ``wave``/``ages``/``zm``/``afe``/``flux(...)``."""
    return cap.get_provider(name, cap.grid)
