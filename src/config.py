"""Shared configuration for the exoplanet / galaxy / compact-object work.

One place that knows where data lives, how big it may get, and which
archive each object class should be pulled from. Every fetch script
imports THIS rather than hard-coding a path, so changing the data root
is a one-line change and nothing silently writes to the home directory.
"""

from __future__ import annotations

import os
import pathlib

# ROOT is this directory's parent (~/Developer/AstroPhysics).
ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
FIGS = ROOT / "figures"
NOTES = ROOT / "notes"

SUBDIRS = {
    "transits": DATA / "transits",      # light curves, transit folders
    "rv": DATA / "rv",                  # radial velocities, stellar params
    "stellar": DATA / "stellar",        # host stars: spectra, parameters
    "galaxies": DATA / "galaxies",      # redshift catalogues, spectra
    "compact": DATA / "compact",        # BH, NS/pulsars, WD
    "photometry": DATA / "photometry",  # bandpasses, calibration
}

#: Nothing in this workspace may exceed this without a deliberate decision.
#: The machine had 32 GiB free and the user cleared 28 GiB to get here, so a
#: silent multi-gigabyte download is a failure, not a convenience.
BUDGET_BYTES = 20 * 1024**3


def ensure_dirs() -> None:
    FIGS.mkdir(parents=True, exist_ok=True)
    NOTES.mkdir(parents=True, exist_ok=True)
    for p in SUBDIRS.values():
        p.mkdir(parents=True, exist_ok=True)


def bytes_on_disk() -> dict[str, int]:
    """Actual disk use per subdirectory, following no symlinks."""
    out: dict[str, int] = {}
    for label, root in SUBDIRS.items():
        total = 0
        if root.is_dir():
            for dirpath, _dirs, files in os.walk(root, followlinks=False):
                for name in files:
                    try:
                        total += (pathlib.Path(dirpath) / name).lstat().st_size
                    except OSError:
                        continue
        out[label] = total
    return out


class Budget(dict):
    """A dict with typed access, so `report["per_directory"].items()` is not
    `items()` on `object` to a type checker."""

    def __init__(self, per: dict[str, int], root: str, total: int) -> None:
        super().__init__(root=root, per_directory=per, total_bytes=total)

    @property
    def per_directory(self) -> dict[str, int]:
        return self["per_directory"]  # type: ignore[return-value]

    @property
    def total_gb(self) -> float:
        return round(self["total_bytes"] / 1024**3, 3)


def budget_report() -> Budget:
    per = bytes_on_disk()
    total = sum(per.values())
    out = Budget(per, str(DATA), total)
    out["budget_gb"] = BUDGET_BYTES // 1024**3
    out["within_budget"] = total <= BUDGET_BYTES
    return out


def human(n: int) -> str:
    """1024-based, matching what `du -h` prints."""
    value = float(n)
    for unit in ("B", "KiB", "MiB", "GiB"):
        if value < 1024 or unit == "GiB":
            return f"{value:.1f} {unit}"
        value /= 1024.0
    return f"{value:.1f} GiB"