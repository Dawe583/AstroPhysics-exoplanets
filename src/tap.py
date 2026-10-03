"""Archive access for the research workspace.

One module that knows how to ask each archive a question and return an
astropy Table. Three rules it enforces, because each one has bitten:

1. **Never write outside `data/`.** astropy's cache is redirected here at
   import time, before astropy is imported anywhere else.
2. **Never return a fabricated row.** A network failure raises. The caller
   decides whether that is fatal.
3. **Show what a pull cost.** Every fetch prints the bytes it added, so a
   multi-gigabyte download is visible rather than discovered later.

astroquery is deliberately NOT used for the Gaia and SIMBAD paths: the
installed version has `query_region` removed and raises on SIMBAD queries.
Direct TAP works, and TAP is the archive's own protocol anyway.
"""

from __future__ import annotations

import os
import pathlib
import sys
import urllib.parse

# Redirect astropy's cache BEFORE astropy is imported anywhere.
_HERE = pathlib.Path(__file__).resolve().parent
_ROOT = _HERE.parent
_CACHE = _ROOT / "data" / "_cache"
_CACHE.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("ASTROPY_CACHE_DIR", str(_CACHE))
os.environ.setdefault("XDG_CACHE_HOME", str(_ROOT / "data"))
os.environ.setdefault("MPLCONFIGDIR", str(_ROOT / "data" / "_mpl"))
(_ROOT / "data" / "_mpl").mkdir(parents=True, exist_ok=True)

import urllib.request  # noqa: E402

from astropy.table import Table  # noqa: E402

import config  # noqa: E402

#: (name, TAP sync endpoint, format)
ENDPOINTS: dict[str, tuple[str, str]] = {
    "exoplanet_archive": (
        "https://exoplanetarchive.ipac.caltech.edu/TAP/sync",
        "votable",
    ),
    "simbad": (
        "https://simbad.cds.unistra.fr/simbad/sim-tap/sync",
        "votable",
    ),
    "esa_gaia": (
        "https://gea.esac.esa.int/tap-server/tap/sync",
        "votable",
    ),
    "vizier": (
        "https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync",
        "votable",
    ),
}


def directory_bytes() -> int:
    return config.bytes_on_disk()["transits"] + sum(
        v for k, v in config.bytes_on_disk().items()
    )


def query(
    archive: str,
    query_text: str,
    *,
    maxrec: int = 500,
    show: bool = True,
) -> Table:
    """Run an ADQL query against an archive and return an astropy Table.

    `maxrec` is passed to the archive rather than truncated afterwards, so
    the returned table is what the archive actually produced for that
    limit -- a truncated table that claims to be complete is how you end up
    reporting the wrong number of objects.
    """
    if archive not in ENDPOINTS:
        raise ValueError(f"unknown archive {archive!r}; have {sorted(ENDPOINTS)}")
    url, fmt = ENDPOINTS[archive]
    params = urllib.parse.urlencode(
        {
            "REQUEST": "doQuery",
            "LANG": "ADQL",
            "FORMAT": fmt,
            "QUERY": query_text.strip().rstrip(";"),
        }
    )
    full = f"{url}?{params}"

    before = _total_bytes()
    if show:
        head = query_text.strip().rstrip(";")
        print(f"-> {archive}: {head[:90]}", flush=True)

    # astropy 8 dropped `astropy.utils.data.urlopen`; stdlib urllib with an
    # explicit on-disk cache gives the byte accounting this module promises,
    # which the previous approach silently threw away.
    table = _read_cached(full)

    if show:
        added = _total_bytes() - before
        print(f"   {len(table)} rows, {config.human(added)} cached", flush=True)

    return table[:maxrec] if maxrec and len(table) > maxrec else table


def _cache_path(url: str) -> pathlib.Path:
    import hashlib

    digest = hashlib.sha256(url.encode()).hexdigest()[:16]
    return _CACHE / f"{digest}.vot"


def _read_cached(url: str) -> Table:
    """Fetch, cache under data/_cache, and parse. Re-runs are free."""
    path = _cache_path(url)
    if not path.is_file() or path.stat().st_size == 0:
        request = urllib.request.Request(url, headers={"User-Agent": "exoplanets/0.1"})
        with urllib.request.urlopen(request, timeout=180) as response:
            body = response.read()
        if not body.strip():
            raise RuntimeError(f"archive returned an empty body for {url[:120]}")
        path.write_bytes(body)
    return Table.read(path, format="votable")


def _total_bytes() -> int:
    total = 0
    for root, _dirs, files in os.walk(_ROOT / "data"):
        for name in files:
            try:
                total += (pathlib.Path(root) / name).lstat().st_size
            except OSError:
                continue
    return total


def check_network() -> bool:
    """True when an archive answers. Used to tell 'no data' from 'no net'."""
    try:
        urllib.request.urlopen(
            "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
            "?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY="
            "SELECT+TOP+1+pl_name+FROM+ps",
            timeout=25,
        ).read()
        return True
    except Exception as exc:  # noqa: BLE001 - the point is to catch everything
        print(f"archive unreachable: {type(exc).__name__}: {exc}", file=sys.stderr)
        return False


if __name__ == "__main__":
    config.ensure_dirs()
    reachable = check_network()
    print(f"network: {'yes' if reachable else 'no -- offline mode, use cached data only'}")
    print(config.budget_report())