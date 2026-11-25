#!/usr/bin/env python
"""Download one real TESS light curve and record what was downloaded.

Run:  /Users/dawe/Developer/AstroPhysics/.venv/bin/python exoplanets/scripts/fetch_tess.py [target]

Targets are the approved systems in .ua/agent-team-plan.json, restricted to the
two with public SPOC 2-minute photometry (TRAPPIST-1, L 98-59). A typo in a
target name does not fail loudly at MAST -- it resolves to a different star and
returns a plausible light curve for the wrong object -- so the name is checked
against this allow-list BEFORE the network is touched.

Every download leaves two files under data/photometry/tess/:
  <slug>.fits   the MAST product, copied byte for byte (never re-encoded, so
                its SPOC header and its sha256 still identify it at the archive)
  <slug>.json   the provenance: obsid, TIC, sector, cadence, cadence and
                finite-flux counts and time spans, flux median, sha256, and the
                exact search arguments used. The archive's own header facts
                (TICID, SECTOR, ORIGIN, TIMEDEL) and its row and quality-flag
                counts are recorded beside lightkurve's quality-masked counts,
                because the two are different numbers; a TICID that disagrees
                with the search row aborts the download instead of being
                written down.

The JSON is written last and atomically, so a FITS file with no sidecar is a
download that did not finish and must not be cited.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import pathlib
import shutil
import sys

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

import config  # noqa: E402

# Keep astropy/lightkurve caches inside data/, same rule as src/tap.py: a
# download may not scatter gigabytes into the home directory. astropy has no
# ASTROPY_CACHE_DIR variable; it caches under $XDG_CACHE_HOME/astropy, so the
# parent that must be redirected is XDG_CACHE_HOME.
os.environ.setdefault("XDG_CACHE_HOME", str(config.DATA / "_cache"))

import numpy as np  # noqa: E402

DATA_ROOT = config.SUBDIRS["photometry"] / "tess"

#: MAST's raw products land here, not next to the curated copy: data/_cache/ is
#: already gitignored, data/photometry/ is not, and 11 MiB of archive download
#: is not a file this workspace means to track twice.
MAST_CACHE = config.DATA / "_cache" / "mast"

#: Approved targets with public TESS SPOC photometry. Adding a name here is a
#: data decision, not a convenience -- hence the allow-list.
TARGETS = ("TRAPPIST-1", "L 98-59")

#: Time formats whose value is days. Anything else (isot, unix, sec) is either
#: not a number of days or not a number at all.
DAY_FORMATS = frozenset({"jd", "mjd", "btjd"})


def check_target(name: str) -> str:
    """Return the canonical target name, or raise before any network call."""
    for known in TARGETS:
        if name.strip().casefold() == known.casefold():
            return known
    raise ValueError(f"unknown target {name!r}; have {list(TARGETS)}")


def slug(target: str) -> str:
    """Filesystem-safe name: 'L 98-59' -> 'L-98-59'."""
    return target.replace(" ", "-")


def product_path(target: str) -> pathlib.Path:
    return DATA_ROOT / f"{slug(check_target(target))}.fits"


def evidence_path(target: str) -> pathlib.Path:
    return DATA_ROOT / f"{slug(check_target(target))}.json"


def summarise(lc) -> dict:
    """The numbers a reader needs to decide whether the curve is usable.

    Refuses a time axis that is not in days: a LightCurve in seconds still
    produces a number, and that number is wrong by 86400.

    Two counts and two spans, because they are two different facts: the
    observation covers `time_span_total_days` / `n_cadences`, while the usable
    data covers `time_span_days` / `n_points` (finite and unmasked). `n_points`
    and `time_span_days` are the original field names and keep meaning the
    usable set; the total set is new and separately named.
    """
    import astropy.units as u
    from astropy.time import TimeDelta

    time = lc.time
    time_format = str(time.format)
    if isinstance(time, TimeDelta):
        # A TimeDelta converts to days exactly, whatever its format.
        values = time.to_value(u.day)
    elif time_format in DAY_FORMATS:
        values = np.asarray(time.value, dtype=float)
    else:
        raise ValueError(f"time axis must be in days, got format {time_format!r}")
    if not np.isfinite(values).all():
        raise ValueError("time axis contains non-finite values")

    # A masked cell is not data even when the bytes behind it are a number.
    raw = getattr(lc.flux, "value", lc.flux)
    flux = np.ma.getdata(raw)
    usable = np.isfinite(flux) & ~np.ma.getmaskarray(raw)
    if not usable.any():
        raise ValueError("no finite flux values in the light curve")
    return {
        "n_cadences": int(values.size),
        "n_points": int(usable.sum()),
        "time_span_total_days": float(values.max() - values.min()),
        "time_span_days": float(values[usable].max() - values[usable].min()),
        "median_flux": float(np.median(flux[usable])),
        "time_unit": "d",
        "time_format": time_format,
    }


def archive_facts(path: pathlib.Path) -> dict:
    """What the archive's own file says, read from its headers and its table.

    Two numbers lightkurve cannot supply. `n_rows_archive` is the file's row
    count; the LightCurve it hands back has already been quality-masked, so
    its cadence count is smaller and the difference is invisible unless both
    are written down. `fits_ticid` is the archive's own identification of the
    star, which is the only thing that can catch a MAST row pointing at the
    wrong TIC.
    """
    from astropy.io import fits

    with fits.open(path) as hdus:
        primary = hdus[0].header
        lightcurve = hdus[1]
        ticid = primary.get("TICID")
        if ticid is None:
            raise RuntimeError(f"{path.name} has no TICID; it cannot be cited")
        quality = np.asarray(lightcurve.data["QUALITY"], dtype=int)
        return {
            "fits_ticid": str(ticid),
            "fits_sector": int(primary["SECTOR"]),
            "fits_origin": str(primary.get("ORIGIN", "")),
            "timedel_d": float(lightcurve.header["TIMEDEL"]),
            "n_rows_archive": int(len(lightcurve.data)),
            "n_quality_flagged": int((quality != 0).sum()),
        }


def check_tic(target: str, tic: str, fits_ticid: str) -> None:
    """Refuse a download whose own header names a different star than the row.

    MAST's row and the file it serves are two claims; only the file's TICID is
    the archive's identification of what was actually observed.
    """
    if str(tic).split()[-1] != fits_ticid:
        raise RuntimeError(
            f"MAST returned a file for TIC {fits_ticid} while the search row "
            f"said TIC {tic} for {target!r}; refusing to record it")


def write_provenance(path: pathlib.Path, evidence: dict) -> None:
    """Atomic: a half-written sidecar is a claim nobody can check."""
    path.parent.mkdir(parents=True, exist_ok=True)
    part = path.with_name(path.name + ".part")
    part.write_text(json.dumps(evidence, indent=2, sort_keys=True) + "\n")
    part.replace(path)


def sha256_of(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def first_curve(products, obsid) -> object:
    """The one light curve download_all returned, or a named failure.

    lightkurve returns a list that can be empty or hold None for a product that
    failed, so indexing it blindly turns a failed download into an IndexError.
    """
    lc = products[0] if products else None
    if lc is None:
        raise RuntimeError(
            f"MAST listed obsid {obsid} but download_all returned no light curve")
    return lc


def fetch(target: str, author: str = "SPOC"):
    """Search MAST, download the best light curve, return (original path, evidence).

    Returns the path of the ARCHIVE'S OWN file, not a re-encoded copy:
    `LightCurve.to_fits()` writes a generic product whose header says
    "Unofficial data product" and drops TICID/EXPTIME, which is exactly the
    provenance a citation needs. The bytes are copied verbatim instead.
    """
    import lightkurve as lk

    search_args = {"target": target, "mission": "TESS", "author": author}
    result = lk.search_lightcurve(**search_args)
    if len(result) == 0:
        raise RuntimeError(
            f"MAST returned 0 TESS/{author} light curves for {target!r}; "
            f"search args were {search_args}")

    entry = result[0]
    row = entry.table
    obsid = row["obsid"][0]
    lc = first_curve(entry.download_all(download_dir=str(MAST_CACHE)), obsid)
    original = pathlib.Path(lc.filename)
    if not original.is_file():
        raise RuntimeError(
            f"lightkurve reported {original} for obsid {obsid} but "
            f"no such file exists")

    evidence = {
        "target": target,
        "fits": product_path(target).name,
        "search_args": search_args,
        "n_products_found": len(result),
        "obsid": str(row["obsid"][0]),
        "tic": str(row["target_name"][0]),
        "mission": str(row["mission"][0]),
        "author": str(row["author"][0]),
        "exptime_s": float(row["exptime"][0]),
        "year": int(row["year"][0]),
        "mast_product": original.name,
        "sha256": sha256_of(original),
        "flux_origin": str(lc.meta.get("FLUX_ORIGIN", "unknown")),
        "source": "MAST via lightkurve search_lightcurve + download_all",
        **summarise(lc),
        **archive_facts(original),
    }
    check_tic(target, evidence["tic"], evidence["fits_ticid"])
    return original, evidence


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("target", nargs="?", default="TRAPPIST-1")
    parser.add_argument("--author", default="SPOC")
    args = parser.parse_args(argv[1:])

    target = check_target(args.target)
    fits_path = product_path(target)
    evidence_file = evidence_path(target)
    fits_path.parent.mkdir(parents=True, exist_ok=True)

    print(f"searching MAST: target={target!r} mission=TESS author={args.author}",
          flush=True)
    original, evidence = fetch(target, author=args.author)

    # Copy the archive's bytes, then prove the copy is the same file. A
    # re-encoded curve cannot be checked against MAST; this one can.
    part = fits_path.with_name(fits_path.name + ".part")
    shutil.copyfile(original, part)
    if sha256_of(part) != evidence["sha256"]:
        part.unlink()
        raise RuntimeError(f"copy of {original} does not match its sha256")
    part.replace(fits_path)

    # The sidecar is the citation, so it may never exist without the file.
    evidence["fits_bytes"] = fits_path.stat().st_size
    write_provenance(evidence_file, evidence)

    print(f"saved {fits_path.relative_to(config.ROOT)} "
          f"({config.human(evidence['fits_bytes'])})", flush=True)
    print(f"saved {evidence_file.relative_to(config.ROOT)}", flush=True)
    print(json.dumps(evidence, indent=2, sort_keys=True), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
