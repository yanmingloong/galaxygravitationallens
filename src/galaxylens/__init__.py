"""galaxylens: gravitational lens modeling library for strong lensing of disk and elliptical galaxies.

galaxylens: strong gravitational lens modeling for disk and elliptical galaxies.

Usage::

    import galaxylens as gl
    cfg = gl.load_config("configs/fit/j2141_barnabe.yaml")
    result = gl.fit(cfg)
    print(result.beta_z, result.m_star, result.f_dm(2.2 * cfg.pipeline.geometry.rd_arcsec))

Public names are resolved lazily (PEP 562).  Importing a light subpackage -- e.g.
``galaxylens.data_pipeline.spectra`` -- therefore does not drag in pandas, autolens or the
mock pipeline; those load the first time one of their names is used.
"""

from __future__ import annotations

from typing import Any

__version__ = "0.2.0"

#: Public name -> subpackage that provides it.
_LAZY = {
    "Pipeline": "api",
    "Stage": "api",
    "analyze": "api",
    "fit": "api",
    "fit_mein": "api",
    "fit_positions": "api",
    "identify": "api",
    "identify_from_image": "api",
    "load_config": "api",
    "load_dataset": "api",
    "mock": "mock_pipeline",
}

__all__ = [
    "fit",
    "fit_mein",
    "fit_positions",
    "load_config",
    "load_dataset",
    "analyze",
    "identify",
    "identify_from_image",
    "mock",
    "Pipeline",
    "Stage",
    "__version__",
]


def __getattr__(name: str) -> Any:
    """Import a public name from its subpackage on first access."""
    if name in _LAZY:
        import importlib

        module = importlib.import_module("galaxylens." + _LAZY[name])
        value = getattr(module, "build_mock_pipeline" if name == "mock" else name)
        globals()[name] = value
        return value
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def __dir__() -> list[str]:
    return sorted(set(globals()) | set(_LAZY))
