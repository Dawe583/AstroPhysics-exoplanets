r"""Earth's heliocentric position, from JPL Horizons.

The launch side needs Earth's position to the same accuracy the target side gets
from the astrometry. Horizons supplies it as a proper vector table rather than a
series fit, which keeps the two halves of the transfer honest with each other.

The table is fetched once and cached as ECSV under ``exoplanets/data/trajectory/``,
so a re-run of the trajectory search is reproducible and works offline. Horizons
is slow and sometimes unavailable; a cached table should not be a single point of
failure.

Usage:

    from trajectory import earth
    earth.ensure_table()                  # fetch if absent, load if present
    r = earth.position_km(2460000.5)      # heliocentric cartesian, km
    v = earth.velocity_km_s(2460000.5)
"""

from __future__ import annotations

import pathlib
import re
import time
from functools import lru_cache

import requests

import numpy as np
from astropy.table import Table
from astropy.time import Time

from .system import AU_KM

DATA_DIR = pathlib.Path(__file__).resolve().parents[2] / "data" / "trajectory"
CACHE = DATA_DIR / "earth_horizons.ecsv"

#: The Sun is fetched at the same epochs. Horizons with CENTER=500@0 returns
#: vectors relative to the SOLAR SYSTEM BARYCENTRE, not the Sun, and the Sun sits
#: up to ~1.3 million km from that barycentre. The difference is under 0.01 AU --
#: invisible at a glance, and it is what makes a "heliocentric" label wrong here.
#: Subtracting the Sun pins the frame with a number instead of a claim.
HORIZONS_SUN_ID = "10"

#: The Newtonian speed ceiling puts the fastest honest Earth-to-Proxima arc at
#: roughly 42 years, so the cached span has to reach past any arrival that arc
#: implies -- a 2026 departure lands in 2068. Running to 2100 covers departures
#: through 2050 at that flight time. Daily sampling over 74 years is 27k rows.
DEFAULT_SPAN = (-730.25, 27000.0)
DEFAULT_STEP = 1.0          # days

HORIZONS_ID = "399"          # Earth, barycentric
HORIZONS_LOCATION = "500@0"  # Solar System barycentre
EPHEM_TYPE = "VECTORS"
CENTER = "500@0"             # what the vectors are relative to


_ENDPOINT = "https://ssd.jpl.nasa.gov/api/horizons.api"

#: astroquery 0.4.11's Horizons wrapper is broken in four separate ways: the
#: constructor rejects ``ephemeris_type`` and ``query_type``, ``raw_response``
#: raises a nonsense error, and ``datetime_jd`` comes back as a corrupted MJD.
#: The service itself is fine, so this queries the documented HTTP API directly
#: and parses the ``$$SOE`` / ``$$EOE`` block, where each row states its own JD.
def _query(start_jd: float, stop_jd: float, step_days: float,
           target: str = HORIZONS_ID) -> list[dict]:
    params = {
        "format": "text",
        "COMMAND": f"'{target}'",
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": f"'{EPHEM_TYPE}'",
        "CENTER": f"'{CENTER}'",
        "START_TIME": f"'JD{start_jd:.6f}'",
        "STOP_TIME": f"'JD{stop_jd:.6f}'",
        "STEP_SIZE": f"'{step_days:g}d'",
        "OUT_UNITS": "'AU-D'",
        "VEC_TABLE": "'2'",
        "REF_PLANE": "'FRAME'",
    }
    # requests, not urlopen: this environment's proxy chain is trusted by
    # requests and rejected by urlopen as self-signed.
    #
    # Horizons rate-limits, and Earth followed immediately by Sun can come back
    # without a block. It is slow, not refusing: retry before blaming anything.
    last = ""
    for attempt in range(3):
        if attempt:
            time.sleep(3.0 * attempt)
        response = requests.get(_ENDPOINT, params=params, timeout=180)
        response.raise_for_status()
        last = response.text
        if "$$SOE" in last:
            return _parse_vectors(last.split("$$SOE")[1].split("$$EOE")[0])
    raise RuntimeError(
        f"Horizons returned no ephemeris block for COMMAND={target} after 3 "
        f"attempts; last response tail:\n{last[-300:]}"
    )


def _parse_vectors(block: str) -> list[dict]:
    """Read the ``X = ...`` / ``VX = ...`` rows of a Horizons vector table."""
    jd_re = re.compile(r"^(\d+\.\d+)\s*=")
    vec_re = re.compile(r"\b(V?[XYZ])\s*=\s*([-+0-9.E]+)")
    rows: list[dict] = []
    current: dict = {}
    for line in block.splitlines():
        line = line.strip()
        if not line:
            continue
        # Horizons writes "<jd> = A.D. ... TDB", then two rows of
        # "X = .. Y = .. Z = ..". The JD line carries no "JD =" prefix.
        jd_match = jd_re.match(line)
        if jd_match:
            if current:
                rows.append(current)
            current = {"datetime_jd": float(jd_match.group(1))}
            continue
        if current:
            for key, value in vec_re.findall(line):
                current[key.lower()] = float(value)
    if current:
        rows.append(current)
    if not rows:
        raise RuntimeError("Horizons vector block held no JD rows")
    keys = ("datetime_jd", "x", "y", "z", "vx", "vy", "vz")
    missing = set(keys) - set(rows[0])
    if missing:
        raise RuntimeError(
            f"Horizons vector rows lack {sorted(missing)}; first row was {rows[0]}"
        )
    return [{k: r[k] for k in keys} for r in rows]


def ensure_table(path: pathlib.Path = CACHE, *, refresh: bool = False,
                 span=DEFAULT_SPAN, step_days: float = DEFAULT_STEP) -> Table:
    """Return the Earth vector table, fetching and caching it if it is absent.

    Horizons is called only when the cache is missing or ``refresh`` is set. An
    existing cache is trusted: it records where it came from in its metadata.
    """
    if path.exists() and not refresh:
        return Table.read(path, format="ascii.ecsv")

    path.parent.mkdir(parents=True, exist_ok=True)
    centre_jd = Time("2026-01-01", format="isot").jd
    start = centre_jd + span[0]
    stop = centre_jd + span[1]

    earth_rows = _query(start, stop, step_days, HORIZONS_ID)
    sun_rows = _query(start, stop, step_days, HORIZONS_SUN_ID)
    sun_by_jd = {r["datetime_jd"]: r for r in sun_rows}
    keys = ("datetime_jd", "x", "y", "z", "vx", "vy", "vz")
    out = Table({k: np.asarray([r[k] for r in earth_rows], dtype=float)
                for k in keys})
    # The Sun's barycentric position at the same epochs, so the reference frame
    # can be checked rather than assumed.
    for k in ("x", "y", "z"):
        out[f"sun_{k}"] = np.asarray(
            [sun_by_jd[r["datetime_jd"]][k] for r in earth_rows], dtype=float)
    out.meta["source"] = (
        f"JPL Horizons HTTP API, COMMAND={HORIZONS_ID} (Earth) and "
        f"COMMAND={HORIZONS_SUN_ID} (Sun), EPHEM_TYPE={EPHEM_TYPE}, "
        f"CENTER={CENTER}"
    )
    out.meta["frame"] = "solar system barycentre; subtract sun_* for heliocentric"
    out.meta["units"] = "position AU, velocity AU/day"
    out.meta["retrieved_utc"] = Time.now().isot
    out.write(path, format="ascii.ecsv", overwrite=True)
    return out


@lru_cache(maxsize=4)
def _read_table(path: pathlib.Path, mtime_ns: int, size: int) -> Table:
    """Parse the cache once per (file, nanosecond mtime, byte size).

    Reading 27k rows of ASCII ECSV takes long enough to dominate a window scan,
    which asks for Earth, its velocity and the Sun's position on both legs of
    every pair. Keying on the file's identity as well as its path means a refetch
    is picked up immediately, so this cannot serve a stale file.

    ``st_mtime_ns`` rather than the float ``st_mtime``: two rewrites inside one
    float-mtime tick would collide and the second would serve the first's table.
    The size is a third, free witness that the bytes changed.
    """
    return Table.read(path, format="ascii.ecsv")


def _table(path: pathlib.Path = CACHE) -> Table:
    if not path.exists():
        return ensure_table(path)
    st = path.stat()
    return _read_table(path, st.st_mtime_ns, st.st_size)


def _interp(tbl: Table, jd: float, names) -> np.ndarray:
    """Linear interpolation of Horizons vectors between tabulated epochs.

    Horizons samples daily and Earth's position moves about 0.017 AU a day, so
    linear interpolation between adjacent samples carries an error of order
    $(\Delta t)^2/8\,|\ddot{\mathbf{r}}|$ -- a few hundred kilometres here. That
    is four orders of magnitude below the target-side uncertainty and is not the
    limiting term.
    """
    jds = np.asarray(tbl["datetime_jd"], dtype=float)
    if jd < jds[0] or jd > jds[-1]:
        raise ValueError(
            f"JD {jd:.3f} is outside the cached table "
            f"[{jds[0]:.1f}, {jds[-1]:.1f}]; refresh with a wider span"
        )
    cols = [np.asarray(tbl[c], dtype=float) for c in names]
    return np.column_stack([np.interp(jd, jds, c) for c in cols])


def position_au(jd: float, path: pathlib.Path = CACHE,
                heliocentric: bool = False) -> np.ndarray:
    r"""Earth's cartesian position, AU.

    Horizons gives the vector relative to the solar system barycentre, which is
    the frame the astrometric target vector is already in. Set
    ``heliocentric`` to subtract the Sun's own position instead.
    """
    tbl = _table(path)
    pos = _interp(tbl, jd, ("x", "y", "z"))[0]
    if heliocentric:
        pos = pos - _interp(tbl, jd, ("sun_x", "sun_y", "sun_z"))[0]
    return pos

def velocity_au_per_day(jd: float, path: pathlib.Path = CACHE) -> np.ndarray:
    """Earth's cartesian velocity, AU/day, in the same barycentric frame."""
    return _interp(_table(path), jd, ("vx", "vy", "vz"))[0]

def position_km(jd: float, path: pathlib.Path = CACHE) -> np.ndarray:
    return position_au(jd, path) * AU_KM


def velocity_km_s(jd: float, path: pathlib.Path = CACHE) -> np.ndarray:
    return velocity_au_per_day(jd, path) * AU_KM / 86400.0


def span(path: pathlib.Path = CACHE):
    tbl = _table(path)
    jds = np.asarray(tbl["datetime_jd"], dtype=float)
    return float(jds[0]), float(jds[-1]), len(jds)


if __name__ == "__main__":
    t = ensure_table()
    lo, hi, n = span()
    print(f"cached {n} epochs, JD {lo:.1f} .. {hi:.1f}")
    print(f"source: {t.meta.get('source')}")
    p = position_km(0.5 * (lo + hi))
    v = velocity_km_s(0.5 * (lo + hi))
    print(f"mid-epoch |r| = {np.linalg.norm(p):.6f} AU "
          f"({np.linalg.norm(p) * AU_KM:.4e} km)")
    print(f"mid-epoch |v| = {np.linalg.norm(v):.6f} km/s")