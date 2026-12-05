"""POST /api/track, through the same entry point Vercel serves (index.py).

Run from the repo root with the engine's environment:
    engine/.venv/bin/python -m pytest web/api/_tests

The database is a stand-in that does what the tracker's three statements do, so these tests
pin down what is written and when. To run the same tests against a real MySQL as well, point
TRACK_TEST_MYSQL_URL at a database whose name ends in `_test` (its two tables are dropped
and recreated for every test):
    TRACK_TEST_MYSQL_URL=mysql://root@127.0.0.1:3306/transprimer_test engine/.venv/bin/python -m pytest web/api/_tests
"""

import os
import ssl
import sys
from datetime import datetime, timezone
from pathlib import Path

import pytest
from fastapi.testclient import TestClient

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import index  # noqa: E402  (first: it puts the engine on the path)
import _track  # noqa: E402

VISITOR = "3f0c2a52-8a51-4c7e-9d0b-6a1f4be2c001"
REAL_MYSQL = os.environ.get("TRACK_TEST_MYSQL_URL", "").strip()


class StandIn:
    """A connection that keeps rows in two lists and knows the tracker's statements."""

    def __init__(self):
        self.visits: list[dict] = []
        self.searches: list[dict] = []
        self.tables = 0

    def cursor(self):
        return self

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def execute(self, sql, params=()):
        if sql in _track.SCHEMA:
            self.tables += 1
        elif sql == _track.INSERT_VISIT:
            visitor, day, first_at, country, region, city, region2, city2, country2 = params
            assert (country, region, city) == (country2, region2, city2)
            row = next((r for r in self.visits if (r["visitor"], r["day"]) == (visitor, day)), None)
            if row is None:
                self.visits.append({"visitor": visitor, "day": day, "first_at": first_at,
                                    "country": country, "region": region, "city": city})
            elif row["country"] is None:
                row.update(country=country, region=region, city=city)
        elif sql == _track.INSERT_SEARCH:
            self.searches.append(dict(zip(_track.SEARCH_COLUMNS, params)))
        else:
            raise AssertionError(f"a statement the stand-in does not know: {sql}")


class RealMySQL:
    """The tracker's own connection to TRACK_TEST_MYSQL_URL, read back with SELECT."""

    def _rows(self, sql):
        import pymysql.cursors
        with _track._connection().cursor(pymysql.cursors.DictCursor) as cur:
            cur.execute(sql)
            return [{**r, "day": str(r["day"])} for r in cur.fetchall()]

    @property
    def visits(self):
        return self._rows("SELECT * FROM visits ORDER BY day, visitor")

    @property
    def searches(self):
        return self._rows("SELECT * FROM searches ORDER BY id")


@pytest.fixture(params=["stand-in", *(["mysql"] if REAL_MYSQL else [])])
def db(request, monkeypatch):
    if request.param == "stand-in":
        fake = StandIn()
        monkeypatch.setattr(_track, "_connection", lambda: fake)
        yield fake
        return
    assert REAL_MYSQL.split("?")[0].endswith("_test"), "TRACK_TEST_MYSQL_URL must name a *_test database"
    monkeypatch.setenv("MYSQL_URL", REAL_MYSQL)
    monkeypatch.setattr(_track, "_conn", None)
    monkeypatch.setattr(_track, "_ready", False)
    with _track._connection().cursor() as cur:
        cur.execute("DROP TABLE IF EXISTS visits, searches")
    monkeypatch.setattr(_track, "_ready", False)     # the next event creates them again
    yield RealMySQL()
    _track._conn.close()


def aware(stored: datetime) -> datetime:
    """A stored timestamp as the instant it is: the columns hold UTC."""
    return stored.replace(tzinfo=timezone.utc)


client = TestClient(index.app)


def post(body):
    return client.post("/api/track", json=body)


# ---- the Eastern day ------------------------------------------------------------------------

def test_day_is_the_eastern_calendar_date_in_winter_and_summer():
    # 04:30 UTC is 23:30 the previous evening under EST (UTC-5)…
    assert _track.eastern_day(datetime(2026, 11, 20, 4, 30, tzinfo=timezone.utc)) == "2026-11-19"
    assert _track.eastern_day(datetime(2026, 11, 20, 5, 0, tzinfo=timezone.utc)) == "2026-11-20"
    # …and under EDT (UTC-4) midnight arrives an hour earlier in UTC.
    assert _track.eastern_day(datetime(2026, 7, 10, 3, 59, tzinfo=timezone.utc)) == "2026-07-09"
    assert _track.eastern_day(datetime(2026, 7, 10, 4, 0, tzinfo=timezone.utc)) == "2026-07-10"


def test_timestamps_are_stored_as_utc_whatever_zone_they_arrive_in():
    from zoneinfo import ZoneInfo
    seoul = datetime(2026, 11, 20, 9, 30, tzinfo=ZoneInfo("Asia/Seoul"))
    assert _track.utc(seoul) == datetime(2026, 11, 20, 0, 30)


# ---- visits ---------------------------------------------------------------------------------

def test_a_visitor_is_one_row_per_day_however_often_the_page_loads(db):
    for _ in range(3):
        assert post({"type": "visit", "visitor": VISITOR}).status_code == 204
    (row,) = db.visits
    assert row["visitor"] == VISITOR
    assert row["day"] == _track.eastern_day(aware(row["first_at"]))
    assert abs((datetime.now(timezone.utc) - aware(row["first_at"])).total_seconds()) < 60


def test_two_visitors_are_two_rows(db):
    post({"type": "visit", "visitor": VISITOR})
    post({"type": "visit", "visitor": VISITOR[:-1] + "2"})
    assert len(db.visits) == 2


def test_the_same_visitor_on_another_day_is_a_new_row(db):
    _track.record(_track.Visit(type="visit", visitor=VISITOR), datetime(2026, 11, 19, 15, tzinfo=timezone.utc))
    _track.record(_track.Visit(type="visit", visitor=VISITOR), datetime(2026, 11, 20, 15, tzinfo=timezone.utc))
    assert [r["day"] for r in db.visits] == ["2026-11-19", "2026-11-20"]


def test_a_load_just_after_eastern_midnight_belongs_to_the_new_day(db):
    _track.record(_track.Visit(type="visit", visitor=VISITOR), datetime(2026, 11, 20, 4, 59, tzinfo=timezone.utc))
    _track.record(_track.Visit(type="visit", visitor=VISITOR), datetime(2026, 11, 20, 5, 1, tzinfo=timezone.utc))
    assert [(r["day"], r["first_at"].hour) for r in db.visits] == [("2026-11-19", 4), ("2026-11-20", 5)]


# ---- where a visit came from ----------------------------------------------------------------

VERCEL_GEO = {"x-vercel-ip-country": "US", "x-vercel-ip-country-region": "MD",
              "x-vercel-ip-city": "Baltimore"}


def test_a_visit_keeps_the_country_region_and_city_vercel_reports(db):
    assert client.post("/api/track", json={"type": "visit", "visitor": VISITOR},
                       headers=VERCEL_GEO).status_code == 204
    (row,) = db.visits
    assert (row["country"], row["region"], row["city"]) == ("US", "MD", "Baltimore")


def test_a_visit_stored_without_a_place_takes_the_next_loads(db):
    first = datetime(2026, 12, 3, 14, tzinfo=timezone.utc)
    visit = _track.Visit(type="visit", visitor=VISITOR)
    _track.record(visit, first)                                      # no place known
    _track.record(visit, datetime(2026, 12, 3, 20, tzinfo=timezone.utc),
                  {"country": "US", "region": "MD", "city": "Baltimore"})
    (row,) = db.visits
    assert (row["country"], row["region"], row["city"]) == ("US", "MD", "Baltimore")
    assert aware(row["first_at"]) == first                           # still the first load's


def test_a_place_known_only_by_country_leaves_region_and_city_empty(db):
    client.post("/api/track", json={"type": "visit", "visitor": VISITOR},
                headers={"x-vercel-ip-country": "IN"})
    client.post("/api/track", json={"type": "visit", "visitor": VISITOR}, headers=VERCEL_GEO)
    (row,) = db.visits
    assert (row["country"], row["region"], row["city"]) == ("IN", None, None)


def test_the_place_is_the_days_first_loads(db):
    client.post("/api/track", json={"type": "visit", "visitor": VISITOR}, headers=VERCEL_GEO)
    client.post("/api/track", json={"type": "visit", "visitor": VISITOR},
                headers={**VERCEL_GEO, "x-vercel-ip-country-region": "NY", "x-vercel-ip-city": "New%20York"})
    (row,) = db.visits
    assert (row["region"], row["city"]) == ("MD", "Baltimore")


def test_a_request_that_did_not_come_through_vercel_stores_no_place(db):
    post({"type": "visit", "visitor": VISITOR})
    (row,) = db.visits
    assert (row["country"], row["region"], row["city"]) == (None, None, None)


def test_a_city_keeps_its_accents(db):
    client.post("/api/track", json={"type": "visit", "visitor": VISITOR}, headers={
        "x-vercel-ip-country": "BR", "x-vercel-ip-country-region": "SP",
        "x-vercel-ip-city": "S%C3%A3o%20Paulo"})
    (row,) = db.visits
    assert row["city"] == "São Paulo"


def test_the_city_is_percent_decoded():
    assert _track.place_of({"x-vercel-ip-country": "BR", "x-vercel-ip-country-region": "SP",
                            "x-vercel-ip-city": "S%C3%A3o%20Paulo"}) == {
        "country": "BR", "region": "SP", "city": "São Paulo"}


@pytest.mark.parametrize("headers, place", [
    ({"x-vercel-ip-country": "KR", "x-vercel-ip-country-region": "11", "x-vercel-ip-city": "Seoul"},
     {"country": "KR", "region": "11", "city": "Seoul"}),
    ({"x-vercel-ip-country": "us"}, {"country": "US"}),                          # country alone
    ({"x-vercel-ip-country-region": "MD", "x-vercel-ip-city": "Baltimore"}, {}),  # no country: nothing
    ({"x-vercel-ip-country": "USA", "x-vercel-ip-city": "Baltimore"}, {}),        # not a country code
    ({"x-vercel-ip-country": "US", "x-vercel-ip-country-region": "Maryland!"}, {"country": "US"}),
    ({"x-vercel-ip-country": "US", "x-vercel-ip-city": "A" * 500}, {"country": "US", "city": "A" * 80}),
    ({"x-vercel-ip-country": "US", "x-vercel-ip-city": "Bal%00timore"}, {"country": "US"}),
    ({}, {}),
])
def test_only_usable_place_values_are_kept(headers, place):
    assert _track.place_of(headers) == place


def test_a_search_stores_no_place(db):
    client.post("/api/track", headers=VERCEL_GEO, json={
        "type": "search", "visitor": VISITOR, "kind": "gene", "query": "GAPDH",
        "species": "human", "gene": "GAPDH", "ok": True})
    (row,) = db.searches
    assert not {"country", "region", "city"} & row.keys()
    assert not db.visits


# ---- searches -------------------------------------------------------------------------------

def test_a_successful_search_keeps_what_was_typed_and_what_it_resolved_to(db):
    r = post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "gapdh",
              "species": "rat", "gene": "Gapdh", "ok": True})
    assert r.status_code == 204
    (row,) = db.searches
    assert {k: row[k] for k in ("visitor", "kind", "query", "species", "gene", "ok")} == {
        "visitor": VISITOR, "kind": "gene", "query": "gapdh", "species": "rat", "gene": "Gapdh", "ok": True}
    assert row["day"] == _track.eastern_day(aware(row["at"]))
    assert (row["error"], row["message"], row["engine"]) == (None, None, None)


def test_a_failed_search_keeps_everything_needed_to_re_run_it(db):
    post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "Gapdh1x",
          "species": "fly", "ok": False, "error": "NOT_FOUND",
          "message": "No fruit fly gene named Gapdh1x at NCBI.", "engine": "same-origin"})
    (row,) = db.searches
    assert row["ok"] == False                                         # noqa: E712 — MySQL hands back 0
    assert (row["query"], row["species"]) == ("Gapdh1x", "fly")      # as typed, not normalized
    assert row["error"] == "NOT_FOUND"
    assert row["message"] == "No fruit fly gene named Gapdh1x at NCBI."
    assert row["engine"] == "same-origin"
    assert row["gene"] is None


def test_a_failure_that_names_no_error_is_still_marked_as_one(db):
    post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "x", "species": "human", "ok": False})
    (row,) = db.searches
    assert row["error"] == "ERROR"


def test_every_search_is_its_own_row(db):
    for _ in range(3):
        post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "GAPDH",
              "species": "human", "gene": "GAPDH", "ok": True})
    assert len(db.searches) == 3


def test_an_accession_search_needs_no_species(db):
    post({"type": "search", "visitor": VISITOR, "kind": "accession", "query": "NM_999999.9",
          "ok": False, "error": "NOT_FOUND", "message": "nope"})
    (row,) = db.searches
    assert row["species"] is None and row["kind"] == "accession"


def test_long_input_is_cut_not_refused(db):
    post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "ACGT" * 5000,
          "species": "human", "ok": False, "error": "NOT_FOUND", "message": "m" * 5000})
    (row,) = db.searches
    assert len(row["query"]) == _track.QUERY_MAX
    assert len(row["message"]) == _track.MESSAGE_MAX


def test_the_longest_values_an_event_may_carry_fit_their_columns(db):
    r = post({"type": "search", "visitor": "v" * 64, "kind": "accession", "query": "é" * 500,
              "ok": False, "error": "E" * 500, "message": "“" * 900, "engine": "same-origin"})
    assert r.status_code == 204
    post({"type": "search", "visitor": "v" * 64, "kind": "gene", "query": "g", "species": "zebrafish",
          "gene": "G" * 500, "ok": True})
    failed, found = db.searches
    assert (len(failed["query"]), len(failed["error"]), len(failed["message"])) == (200, 64, 500)
    assert len(found["gene"]) == 64


@pytest.mark.parametrize("body", [
    {"type": "search", "visitor": VISITOR, "kind": "gene", "query": "GAPDH", "species": "martian", "ok": True},
    {"type": "search", "visitor": VISITOR, "kind": "protein", "query": "GAPDH", "ok": True},
    {"type": "search", "visitor": VISITOR, "kind": "gene", "query": "", "ok": True},
    {"type": "search", "visitor": "x", "kind": "gene", "query": "GAPDH", "ok": True},
    {"type": "visit", "visitor": "has spaces and $ signs"},
    {"type": "click", "visitor": VISITOR},
    {"visitor": VISITOR},
])
def test_malformed_events_are_refused_and_store_nothing(db, body):
    assert post(body).status_code == 422
    assert not db.visits and not db.searches


# ---- never in the page's way ----------------------------------------------------------------

def test_without_a_database_the_event_is_accepted_and_dropped(monkeypatch):
    monkeypatch.delenv("MYSQL_URL", raising=False)
    assert _track._connection() is None
    assert post({"type": "visit", "visitor": VISITOR}).status_code == 204


def test_a_database_failure_is_not_the_callers_problem(monkeypatch):
    def boom():
        raise RuntimeError("server unreachable")
    monkeypatch.setattr(_track, "_connection", boom)
    assert post({"type": "visit", "visitor": VISITOR}).status_code == 204


def test_a_connection_string_that_cannot_be_read_is_not_the_callers_problem_either(monkeypatch):
    monkeypatch.setenv("MYSQL_URL", "mongodb+srv://user:pw@cluster0.example.net/transprimer")
    with pytest.raises(ValueError):
        _track.settings()
    assert post({"type": "visit", "visitor": VISITOR}).status_code == 204


def test_a_connection_dropped_while_idle_is_replaced(db):
    if not isinstance(db, RealMySQL):
        pytest.skip("the stand-in has no connection to drop")
    post({"type": "visit", "visitor": VISITOR})
    _track._conn.close()
    post({"type": "search", "visitor": VISITOR, "kind": "gene", "query": "GAPDH",
          "species": "human", "gene": "GAPDH", "ok": True})
    assert len(db.visits) == 1 and len(db.searches) == 1


# ---- where the database is ------------------------------------------------------------------

@pytest.fixture
def env(monkeypatch):
    for name in ("MYSQL_URL", "MYSQL_SSL", "MYSQL_SSL_CA"):
        monkeypatch.delenv(name, raising=False)
    return monkeypatch


def test_the_connection_string_is_taken_apart(env):
    env.setenv("MYSQL_URL", "mysql://tracker:p%40ss%3Aw%2Frd@db.example.com:25060/transprimer")
    where = _track.settings()
    assert {k: where[k] for k in ("host", "port", "user", "password", "database")} == {
        "host": "db.example.com", "port": 25060, "user": "tracker",
        "password": "p@ss:w/rd", "database": "transprimer"}


def test_the_port_defaults_to_mysqls(env):
    env.setenv("MYSQL_URL", "mysql://tracker:pw@db.example.com/transprimer")
    assert _track.settings()["port"] == 3306


@pytest.mark.parametrize("url", [
    "mysql://tracker:pw@db.example.com:3306",          # no database
    "mysql:///transprimer",                             # no host
    "postgres://tracker:pw@db.example.com/transprimer",
])
def test_an_incomplete_connection_string_is_refused(env, url):
    env.setenv("MYSQL_URL", url)
    with pytest.raises(ValueError):
        _track.settings()


def test_a_remote_database_is_encrypted_unless_told_otherwise(env):
    env.setenv("MYSQL_URL", "mysql://tracker:pw@db.example.com/transprimer")
    tls = _track.settings()["ssl"]
    assert isinstance(tls, ssl.SSLContext) and tls.verify_mode == ssl.CERT_NONE
    env.setenv("MYSQL_SSL", "verify")
    tls = _track.settings()["ssl"]
    assert tls.verify_mode == ssl.CERT_REQUIRED and tls.check_hostname
    env.setenv("MYSQL_SSL", "off")
    assert _track.settings()["ssl"] is None
    env.setenv("MYSQL_SSL", "maybe")
    with pytest.raises(ValueError):
        _track.settings()


def test_a_database_on_this_machine_is_not_encrypted_by_default(env):
    env.setenv("MYSQL_URL", "mysql://root@127.0.0.1:3306/transprimer_test")
    where = _track.settings()
    assert where["ssl"] is None and where["password"] == ""


def test_the_engine_still_answers_every_other_route():
    assert client.get("/api/health").status_code == 200
    assert client.get("/api/track").status_code == 405     # POST only
