"""Tests for the P0.1/P0.3 citation + ephemeris slice.

Run with:

    ~/Developer/AstroPhysics/.venv/bin/python exoplanets/tests/test_target_ephemeris.py

Plain script, no pytest: the workspace venv does not ship pytest and
tests/test_trajectory.py / test_tess_download.py already run this way.

No network here. What is tested is everything that can be wrong without one:
the ADQL the archive is asked, the bibcode extraction from the reference cell,
the masked-vs-empty rule, the provenance sidecar, and the failure evidence. The
last test runs only when a real slice is on disk, and then checks that the
sidecar still describes that exact file.
"""

from __future__ import annotations

import json
import pathlib
import sys
import tempfile
from datetime import datetime

import numpy as np
from astropy.table import Table

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "scripts"))

import fetch_target_ephemeris as F  # noqa: E402

#: A real ps pl_refname cell, copied from the archive's answer, not retyped from
#: memory: the bibcode and the refstr are both in it.
REAL_REFNAME = (
    "<a refstr=MALLORQUIN_ET_AL_2024 "
    "href=https://ui.adsabs.harvard.edu/abs/2024A&A...689A.132M/abstract "
    "target=ref>Mallorqu&iacute;n et al. 2024</a>"
)


def raises(match: str, exc_type=ValueError):
    import contextlib

    @contextlib.contextmanager
    def ctx():
        try:
            yield
        except exc_type as exc:
            assert match in str(exc), f"expected {match!r} in {exc!r}"
        else:
            raise AssertionError(f"no {exc_type.__name__} mentioning {match!r}")

    return ctx()


def test_adql_quote_escapes_the_apostrophe():
    """Barnard's star is the whole reason this function exists."""
    assert F.adql_quote("Barnard's star") == "'Barnard''s star'"
    assert F.adql_quote("AU Mic") == "'AU Mic'"
    with raises("non-empty"):
        F.adql_quote("   ")
    with raises("non-empty"):
        F.adql_quote(None)


def test_build_query_names_every_target_and_escapes_it():
    query = F.build_query("pscomppars", F.PSCOMP_COLUMNS)
    assert query.startswith("SELECT "), query
    assert "\nFROM pscomppars\n" in query, query
    assert "Barnard''s star" in query, query
    assert "Barnard's star" not in query, "an unescaped apostrophe breaks the query"
    for host in F.TARGETS:
        assert host.replace("'", "''") in query, host
    assert len(F.TARGETS) == 5, F.TARGETS


def test_build_query_carries_the_ephemeris_and_citation_columns():
    for column in ("pl_orbpererr1", "pl_orbpererr2", "pl_tranmiderr1",
                   "pl_tranmiderr2", "pl_orbeccen", "pl_imppar", "disc_pubdate"):
        assert column in F.build_query("pscomppars", F.PSCOMP_COLUMNS), column
    ps_query = F.build_query("ps", F.PS_COLUMNS, where=F.PS_WHERE)
    for column in ("pl_refname", "st_refname", "default_flag"):
        assert column in ps_query, column
    # One solution per planet, else every published solution comes back.
    assert "WHERE default_flag = 1 AND hostname IN (" in ps_query, ps_query


def test_build_query_refuses_an_unknown_table_or_empty_request():
    with raises("pscomppars or ps"):
        F.build_query("pscomppar", F.PSCOMP_COLUMNS)
    with raises("no columns"):
        F.build_query("ps", ())
    with raises("no hosts"):
        F.build_query("ps", F.PSCOMP_COLUMNS, hosts=())


def test_refname_fields_extracts_the_ads_bibcode():
    refstr, bibcode = F.refname_fields(REAL_REFNAME)
    assert refstr == "MALLORQUIN_ET_AL_2024", refstr
    assert bibcode == "2024A&A...689A.132M", bibcode


def test_refname_fields_returns_none_rather_than_a_placeholder():
    """Masked is not 'no citation' and is not an empty string either."""
    assert F.refname_fields(None) == (None, None)
    assert F.refname_fields(np.ma.masked) == (None, None)
    assert F.refname_fields("   ") == (None, None)
    # An anchor with no ADS href: refstr known, bibcode unknown. Not a guess.
    assert F.refname_fields("<a refstr=SOME_PAPER_2020>x</a>") == ("SOME_PAPER_2020", None)


def test_bibcode_columns_are_masked_not_blank():
    table = Table({
        "pl_name": ["Barnard b", "Proxima Cen d"],
        "pl_refname": [REAL_REFNAME, np.ma.masked],
        "st_refname": [REAL_REFNAME, REAL_REFNAME],
    })
    F.add_bibcodes(table)
    assert list(table["pl_bibcode_from_refname"].mask) == [False, True], (
        list(table["pl_bibcode_from_refname"].mask))
    assert table["pl_bibcode_from_refname"][0] == "2024A&A...689A.132M"
    assert list(table["st_bibcode_from_refname"].mask) == [False, False]
    # A table without reference columns must not grow fake ones.
    bare = Table({"pl_name": ["x"]})
    F.add_bibcodes(bare)
    assert bare.colnames == ["pl_name"], bare.colnames


def test_missing_columns_keeps_request_order():
    assert F.missing_columns(("a", "b", "c"), ("c", "a")) == ["b"]
    assert F.missing_columns(("a",), ("a", "b")) == []


def test_table_entry_records_query_utc_rows_and_hash():
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "slice.ecsv"
        table = Table({"pl_name": ["TRAPPIST-1 b", "AU Mic c"],
                       "hostname": ["TRAPPIST-1", "AU Mic"]})
        table.write(path, format="ascii.ecsv")
        entry = F.table_entry("pscomppars", "SELECT 1", table, path,
                              ("pl_name", "hostname", "pl_bibcode"), F.utc_now())
        assert entry["rows"] == 2, entry["rows"]
        assert entry["rows_per_host"]["TRAPPIST-1"] == 1
        assert entry["rows_per_host"]["Barnard's star"] == 0
        assert entry["missing_columns"] == ["pl_bibcode"], entry["missing_columns"]
        assert entry["ecsv_sha256"] == F.sha256_file(path)
        assert entry["ecsv_bytes"] == path.stat().st_size
        assert entry["query"] == "SELECT 1"
        # A UTC stamp that parses: a provenance file nobody can date is not one.
        parsed = datetime.fromisoformat(entry["retrieved_utc"].replace("Z", "+00:00"))
        assert parsed.tzinfo is not None, entry["retrieved_utc"]


def test_failure_entry_keeps_the_exact_exception_and_writes_no_file():
    import urllib.error

    exc = RuntimeError("archive returned an empty body")
    entry = F.failure_entry("ps", "SELECT x FROM ps", exc)
    assert entry["error_type"] == "RuntimeError", entry
    assert entry["error"] == "archive returned an empty body", entry
    assert entry["no_file_written"] is True
    assert entry["query"] == "SELECT x FROM ps"

    http = urllib.error.HTTPError(
        "https://example.invalid", 400, "Bad Request", {},
        __import__("io").BytesIO(
            b'<VOTABLE><RESOURCE><INFO name="QUERY_STATUS" value="ERROR">'
            b"ORA-00904: 'PL_BIBCODE': invalid identifier</INFO></RESOURCE></VOTABLE>"))
    entry = F.failure_entry("pscomppars", "SELECT pl_bibcode", http)
    assert entry["http_status"] == 400, entry
    assert entry["archive_info"] == "ORA-00904: 'PL_BIBCODE': invalid identifier", entry


def test_provenance_round_trips_atomically():
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / F.PROVENANCE_NAME
        F.write_provenance(path, {"status": "ok", "tables": [], "failures": []})
        assert json.loads(path.read_text())["status"] == "ok"
        assert not path.with_name(path.name + ".part").exists()


def test_saved_slice_matches_its_provenance():
    """Runs only when the real slice is on disk; that is the citation check."""
    out = pathlib.Path(F.config.SUBDIRS["transits"])
    sidecar = out / F.PROVENANCE_NAME
    if not sidecar.is_file():
        print("         (skipped: slice not fetched yet)")
        return
    provenance = json.loads(sidecar.read_text())
    assert provenance["status"] in ("ok", "partial"), provenance["status"]
    assert provenance["targets"] == list(F.TARGETS), provenance["targets"]
    assert provenance["tables"], "a successful slice with no table entry is a lie"
    for entry in provenance["tables"]:
        path = out / entry["ecsv"]
        assert path.is_file(), path
        assert entry["ecsv_sha256"] == F.sha256_file(path), (
            f"{path.name}: sidecar hash does not describe the file on disk")
        table = Table.read(path, format="ascii.ecsv")
        assert len(table) == entry["rows"], (
            f"{path.name}: {entry['rows']} claimed vs {len(table)} on disk")
        assert entry["missing_columns"] == [], entry["missing_columns"]
        for host in F.TARGETS:
            assert host in set(table["hostname"]), host
        # TRAPPIST-1 has seven planets; a slice that lost one is not a slice.
        assert entry["rows_per_host"]["TRAPPIST-1"] == 7, entry["rows_per_host"]
        # Per-host counts must add up to the row count the sidecar claims.
        assert sum(entry["rows_per_host"].values()) == entry["rows"], entry
    # Both slices cover the same 22 planets.
    assert [entry["rows"] for entry in provenance["tables"]] == [22, 22], (
        [entry["rows"] for entry in provenance["tables"]])
    probe = provenance["pl_bibcode_probe"]
    assert "pl_bibcode" in probe["query"], probe


if __name__ == "__main__":
    failures = 0
    for name, fn in sorted(globals().items()):
        if not name.startswith("test_") or not callable(fn):
            continue
        try:
            fn()
            print(f"  [OK]   {name}")
        except AssertionError as exc:
            failures += 1
            print(f"  [FAIL] {name}\n         {exc}")
    print()
    if failures:
        print(f"{failures} test(s) FAILED")
        raise SystemExit(1)
    print("all target ephemeris tests passed")
