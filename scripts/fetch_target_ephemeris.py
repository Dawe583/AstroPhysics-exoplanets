#!/usr/bin/env python
"""P0.1 / P0.3 data slice: citation + ephemeris for the five approved systems.

Run:  /Users/dawe/Developer/AstroPhysics/.venv/bin/python scripts/fetch_target_ephemeris.py

Writes under data/transits/:
  target_citation_ephemeris.ecsv           -- pscomppars: ephemerides + errors
  target_citation_refs.ecsv                -- ps default solution: references
  target_citation_ephemeris.provenance.json -- query text, UTC, row counts, sha256

Two tables because neither one answers "which paper, and how well" alone:
`pscomppars` carries pl_orbpererr1/2, pl_tranmiderr1/2, pl_orbeccen, pl_imppar
and disc_pubdate but has **no reference column at all**; `ps` carries
pl_refname/st_refname but repeats every published solution per planet (112 rows
for these five hosts, 22 with default_flag = 1).

`pl_bibcode` -- the field the research brief asks for -- is not a column of this
deployment: the archive answers ORA-00904, recorded verbatim in the provenance
sidecar. The bibcode *is* inside pl_refname/st_refname as an ADS URL, so it is
extracted into pl_bibcode_from_refname rather than invented. Masked stays masked.

Which table to trust, measured on the 2026-11 retrieval and not assumed:
`ps`'s default solution row masks pl_tranmid and both errors for all seven
TRAPPIST-1 planets, Barnard b/c/d/e, AU Mic d, and Proxima Cen b/d, while
`pscomppars` has them -- except Proxima Cen d, whose epoch is masked in
`pscomppars` too. So P0.3 (ephemeris with errors) comes from pscomppars;
`ps` is used only for the reference columns. Never take a value from one and
an error from the other without saying so.

`pl_orbpererr2`/`pl_tranmiderr2` come back **negative** from the archive (the
lower bound's sign). Stored as returned -- do not negate twice.
"""

from __future__ import annotations

import hashlib
import pathlib
import re
import sys
import urllib.error
from datetime import datetime, timezone

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "src"))

import numpy as np  # noqa: E402

import config  # noqa: E402
import fetch  # noqa: E402  (reuse save(): ECSV, atomic, budget-aware)
import tap  # noqa: E402

#: The five approved systems, spelled exactly as the archive spells them.
#: `Barnard's star` carries an apostrophe and `Proxima Cen` is not `Alpha Cen`.
TARGETS: tuple[str, ...] = (
    "TRAPPIST-1",
    "L 98-59",
    "Proxima Cen",
    "Barnard's star",
    "AU Mic",
)

#: Requested per the brief. `disc_pubdate` is the only citation-ish field
#: pscomppars has; pl_bibcode is probed separately because it does not exist.
PSCOMP_COLUMNS: tuple[str, ...] = (
    "pl_name", "hostname", "disc_pubdate",
    "pl_orbper", "pl_orbpererr1", "pl_orbpererr2",
    "pl_tranmid", "pl_tranmiderr1", "pl_tranmiderr2",
    "pl_orbeccen", "pl_imppar",
)

PS_COLUMNS: tuple[str, ...] = PSCOMP_COLUMNS + (
    "soltype", "default_flag", "pl_refname", "st_refname",
)

PS_WHERE = "default_flag = 1"  # one solution per planet; without it, 112 rows

PROVENANCE_NAME = "target_citation_ephemeris.provenance.json"

_REFSTR = re.compile(r"refstr=([^\s>]+)")  # stops at the attribute end, not at EOF
_ADS_BIBCODE = re.compile(r"/abs/([^/\s]+)/")
_QUERY_STATUS = re.compile(
    r'<INFO name="QUERY_STATUS" value="[^"]*">\s*(.*?)\s*</INFO>', re.S)


def adql_quote(value: str) -> str:
    """ADQL string literal. `Barnard's star` is the one that needs this."""
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"host name must be a non-empty string, got {value!r}")
    return "'" + value.replace("'", "''") + "'"


def build_query(
    table: str,
    columns: tuple[str, ...],
    hosts: tuple[str, ...] = TARGETS,
    where: str = "",
) -> str:
    """The exact text sent to the archive, so it can be re-run and diffed."""
    if table not in ("pscomppars", "ps"):
        raise ValueError(f"table must be pscomppars or ps, got {table!r}")
    if not columns:
        raise ValueError("no columns requested")
    if not hosts:
        raise ValueError("no hosts requested")
    clause = "hostname IN (" + ", ".join(adql_quote(h) for h in hosts) + ")"
    if where:
        clause = f"{where} AND {clause}"
    return (
        "SELECT " + ", ".join(columns) + "\n"
        f"FROM {table}\n"
        f"WHERE {clause}\n"
        "ORDER BY hostname, pl_name"
    )


def refname_fields(value) -> tuple[str | None, str | None]:
    """(refstr, ADS bibcode) from an archive reference cell, else (None, None).

    The archive stores a reference as an HTML anchor whose href is an ADS URL,
    so the bibcode is literally in the cell: `2024A&A...689A.132M`. A masked or
    unparseable cell returns None -- a placeholder string would be a citation
    nobody can look up.
    """
    if value is None or value is np.ma.masked:
        return (None, None)
    text = str(value)
    if not text.strip():
        return (None, None)
    ref = _REFSTR.search(text)
    bib = _ADS_BIBCODE.search(text)
    return (ref[1] if ref else None, bib[1] if bib else None)


def add_bibcodes(table) -> None:
    """Add pl_bibcode_from_refname / st_bibcode_from_refname as masked columns.

    Masked, not empty: "the archive cell had no ADS link" and "the bibcode is
    the empty string" must not look the same to the next script.
    """
    for ref_col, out_col in (
        ("pl_refname", "pl_bibcode_from_refname"),
        ("st_refname", "st_bibcode_from_refname"),
    ):
        if ref_col not in table.colnames:
            continue
        found = [refname_fields(v)[1] for v in table[ref_col]]
        values = np.array([b or "" for b in found], dtype="U200")
        table[out_col] = np.ma.MaskedArray(
            values, mask=[b is None for b in found])


def missing_columns(requested: tuple[str, ...], present) -> list[str]:
    """Columns asked for that the archive did not return, in request order."""
    return [c for c in requested if c not in present]


def sha256_file(path: pathlib.Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace(
        "+00:00", "Z")


def table_entry(
    table_name: str,
    query_text: str,
    table,
    path: pathlib.Path,
    requested: tuple[str, ...],
    retrieved_utc: str,
) -> dict:
    """Everything needed to re-run this query and check this file is its result."""
    return {
        "archive": "exoplanet_archive",
        "endpoint": tap.ENDPOINTS["exoplanet_archive"][0],
        "table": table_name,
        "query": query_text,
        "retrieved_utc": retrieved_utc,
        "rows": len(table),
        "rows_per_host": {
            h: int(np.count_nonzero(np.asarray(table["hostname"], dtype=object) == h))
            for h in TARGETS
        },
        "planets": sorted(str(p) for p in table["pl_name"]),
        "columns_requested": list(requested),
        "columns_returned": list(table.colnames),
        "missing_columns": missing_columns(requested, table.colnames),
        "ecsv": path.name,
        "ecsv_bytes": path.stat().st_size,
        "ecsv_sha256": sha256_file(path),
    }


def failure_entry(table_name: str, query_text: str, exc: BaseException) -> dict:
    """The failure, verbatim: a slice that failed must not look like one that worked."""
    entry = {
        "table": table_name,
        "query": query_text,
        "error_type": type(exc).__name__,
        "error": str(exc),
        "no_file_written": True,
    }
    if isinstance(exc, urllib.error.HTTPError):
        entry["http_status"] = exc.code
        try:
            body = exc.read().decode("utf-8", "replace") if exc.fp else ""
        except Exception:  # noqa: BLE001 - evidence is best-effort, not a crash
            body = ""
        entry["archive_body"] = body[:2000]
        found = _QUERY_STATUS.search(body)
        entry["archive_info"] = found[1] if found else None
    return entry


def probe_absent_column(column: str = "pl_bibcode", table: str = "pscomppars") -> dict:
    """Ask the archive for `column` and record what it says.

    The brief names pl_bibcode; this deployment does not have it. The probe
    turns that from a claim into a recorded archive response.
    """
    query_text = f"SELECT TOP 1 {column} FROM {table}"
    probe = {"column": column, "table": table, "query": query_text}
    try:
        got = tap.query("exoplanet_archive", query_text, maxrec=0, show=False)
    except urllib.error.HTTPError as exc:
        probe["http_status"] = exc.code
        try:
            body = exc.read().decode("utf-8", "replace") if exc.fp else ""
        except Exception:  # noqa: BLE001
            body = ""
        found = _QUERY_STATUS.search(body)
        probe["archive_info"] = found[1] if found else None
        probe["archive_body"] = body[:2000]
        probe["conclusion"] = f"{column} is not a column of {table} in this deployment"
    except Exception as exc:  # noqa: BLE001 - offline, DNS, timeout all land here
        probe["error_type"] = type(exc).__name__
        probe["error"] = str(exc)
        probe["conclusion"] = "probe inconclusive: archive did not answer"
    else:
        probe["http_status"] = 200
        probe["columns_returned"] = list(got.colnames)
        probe["conclusion"] = f"{column} exists in {table}"
    return probe


def write_provenance(path: pathlib.Path, data: dict) -> pathlib.Path:
    """Atomic JSON, same `.part`-then-rename rule as the ECSV writer."""
    import json

    part = path.with_name(path.name + ".part")
    part.write_text(json.dumps(data, indent=2, sort_keys=False) + "\n")
    part.replace(path)
    return path


def main(argv: list[str]) -> int:
    config.ensure_dirs()
    out = config.SUBDIRS["transits"]
    retrieved_utc = utc_now()

    print("archive reachability:", "yes" if tap.check_network() else "NO")
    print("targets:", ", ".join(TARGETS))

    jobs = (
        ("pscomppars", PSCOMP_COLUMNS, "", "target_citation_ephemeris"),
        ("ps", PS_COLUMNS, PS_WHERE, "target_citation_refs"),
    )

    entries: list[dict] = []
    failures: list[dict] = []
    for table_name, columns, where, name in jobs:
        query_text = build_query(table_name, columns, TARGETS, where)
        print(f"\n=== {table_name} -> {name}.ecsv ===", flush=True)
        try:
            table = tap.query("exoplanet_archive", query_text, maxrec=0)
        except Exception as exc:  # noqa: BLE001 - record, do not fabricate
            failures.append(failure_entry(table_name, query_text, exc))
            print(f"   STEP FAILED: {type(exc).__name__}: {exc}", file=sys.stderr)
            continue
        if table_name == "ps":
            add_bibcodes(table)
        path = fetch.save(
            table, name, "transits",
            f"{len(table)} planets across {len(TARGETS)} systems, "
            f"{retrieved_utc}")
        entries.append(
            table_entry(table_name, query_text, table, path, columns, retrieved_utc))

    probe = probe_absent_column()

    status = "ok" if not failures else ("failed" if not entries else "partial")
    provenance = {
        "slice": "P0.1 citation + P0.3 ephemeris, five approved systems",
        "status": status,
        "retrieved_utc": retrieved_utc,
        "targets": list(TARGETS),
        "pl_bibcode_probe": probe,
        "tables": entries,
        "failures": failures,
    }
    path = write_provenance(out / PROVENANCE_NAME, provenance)

    print("\n" + "=" * 60)
    print(f"status: {status}")
    for entry in entries:
        print(f"  {entry['table']:11} {entry['rows']:3} rows  "
              f"sha256 {entry['ecsv_sha256'][:16]}  {entry['ecsv']}")
    print(f"  pl_bibcode: {probe['conclusion']}")
    for failure in failures:
        print(f"  FAILED {failure['table']}: {failure['error_type']}: "
              f"{failure['error']}", file=sys.stderr)
    print(f"provenance: {path}")
    return 0 if not failures else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
