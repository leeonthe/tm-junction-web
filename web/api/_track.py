"""POST /api/track — who visited, and what they searched.

Two MySQL tables, both append-only and kept indefinitely:

  visits    one row per visitor per Eastern day. The day's first page load inserts it;
            every later load that day changes nothing. "Visitors on a day" is a count of
            that day's rows. It also keeps where the visitor was that day: country, region
            (a US state, a province) and city, from the first load that came with one.
  searches  one row per search the user started: what was typed, for which species, what
            it resolved to. A FAILED search additionally keeps the error code, the message
            the user saw and which engine answered, so it can be re-run.

The visitor is a random id the page keeps in localStorage (see web/src/lib/track.ts). No
IP address, user agent or pasted sequence is stored.

The place is Vercel's own lookup of the caller's IP, which it attaches to every request as
x-vercel-ip-* headers; a browser cannot set them. City level is as fine as it goes, and it
is an estimate: a VPN reports the VPN's city, a campus network usually the campus. A request
that did not come through Vercel has no such headers and stores no place.

`day` is the calendar date in America/New_York — a day runs midnight to midnight Eastern,
through both EST and EDT. Timestamps themselves are UTC, in DATETIME columns, which carry
no time zone of their own.

This lives beside the engine, not in it: `_engine` is a vendored copy that is overwritten
from ../engine on every sync, and the standalone engine host has no business holding the
database credentials. The leading underscore keeps Vercel from serving this file as a
function of its own; index.py routes /api/track here.

Nothing here may ever break the page. Without MYSQL_URL the endpoint accepts the event and
stores nothing; a database error is logged and swallowed. The caller gets 204 either way.
"""

from __future__ import annotations

import logging
import os
import re
import ssl
import threading
from datetime import datetime, timezone
from typing import Annotated, Any, Literal, Mapping, Optional, Union
from urllib.parse import unquote, urlsplit
from zoneinfo import ZoneInfo

from fastapi import Body, FastAPI, Request, Response
from pydantic import BaseModel, Field, field_validator

from app.species import SPECIES

log = logging.getLogger("track")

EASTERN = ZoneInfo("America/New_York")
SPECIES_SLUGS = frozenset(s.slug for s in SPECIES)

#: What was typed is kept as typed, but never more than this: a sequence pasted into the
#: search box by mistake must not become a kilobase row.
QUERY_MAX = 200
GENE_MAX = 64
ERROR_MAX = 64
MESSAGE_MAX = 500
CITY_MAX = 80

_COUNTRY = re.compile(r"[A-Z]{2}")          # ISO 3166-1 alpha-2: "US"
_REGION = re.compile(r"[A-Z0-9]{1,3}")      # the ISO 3166-2 part after the country: "MD", "11"

Visitor = Annotated[str, Field(pattern=r"^[A-Za-z0-9-]{8,64}$")]


def _cap(n: int):
    def cut(v: Any) -> Any:
        return v[:n] if isinstance(v, str) else v
    return cut


class Visit(BaseModel):
    type: Literal["visit"]
    visitor: Visitor


class Search(BaseModel):
    type: Literal["search"]
    visitor: Visitor
    kind: Literal["gene", "accession"]
    query: str = Field(min_length=1)
    species: Optional[str] = None
    gene: Optional[str] = None
    ok: bool
    error: Optional[str] = None
    message: Optional[str] = None
    engine: Optional[Literal["configured", "same-origin"]] = None

    _cap_query = field_validator("query", mode="before")(_cap(QUERY_MAX))
    _cap_gene = field_validator("gene", mode="before")(_cap(GENE_MAX))
    _cap_error = field_validator("error", mode="before")(_cap(ERROR_MAX))
    _cap_message = field_validator("message", mode="before")(_cap(MESSAGE_MAX))

    @field_validator("species")
    @classmethod
    def _known_species(cls, v: Optional[str]) -> Optional[str]:
        if v is not None and v not in SPECIES_SLUGS:
            raise ValueError(f"unknown species {v!r}")
        return v


Event = Annotated[Union[Visit, Search], Field(discriminator="type")]


def eastern_day(now: datetime) -> str:
    """The calendar date in Eastern time of a timezone-aware instant, as YYYY-MM-DD."""
    return now.astimezone(EASTERN).strftime("%Y-%m-%d")


def place_of(headers: Mapping[str, str]) -> dict:
    """Where Vercel says a request came from, as the fields a visit stores.

    Each of country / region / city is present only when Vercel supplied a usable value.
    A region or city without a country is dropped: "MD" alone names nothing.
    """
    country = (headers.get("x-vercel-ip-country") or "").strip().upper()
    if not _COUNTRY.fullmatch(country):
        return {}
    place = {"country": country}
    region = (headers.get("x-vercel-ip-country-region") or "").strip().upper()
    if _REGION.fullmatch(region):
        place["region"] = region
    # The city arrives percent-encoded: "S%C3%A3o%20Paulo".
    city = " ".join(unquote(headers.get("x-vercel-ip-city") or "").split())[:CITY_MAX]
    if city and city.isprintable():
        place["city"] = city
    return place


def utc(now: datetime) -> datetime:
    """A timezone-aware instant as the UTC wall-clock value a DATETIME column holds."""
    return now.astimezone(timezone.utc).replace(tzinfo=None)


SEARCH_COLUMNS = ("visitor", "day", "at", "kind", "query", "ok",
                  "species", "gene", "error", "message", "engine")


def search_row(ev: Search, now: datetime) -> dict:
    """The row a search is stored as, by column. What does not apply is NULL."""
    row: dict = dict.fromkeys(SEARCH_COLUMNS)
    row.update(visitor=ev.visitor, day=eastern_day(now), at=utc(now),
               kind=ev.kind, query=ev.query, ok=ev.ok, species=ev.species or None)
    if ev.ok:
        row["gene"] = ev.gene or None
    else:
        # What re-running a failure needs beyond query + species.
        row.update(error=ev.error or "ERROR", message=ev.message or None, engine=ev.engine or None)
    return row


# The usage dashboard (the transprimerDB repo) reads these two tables; a change here is a
# change there. Text compares byte for byte (utf8mb4_bin): "Gapdh" and "GAPDH" are two genes.
SCHEMA = (
    """
    CREATE TABLE IF NOT EXISTS visits (
        visitor   VARCHAR(64)  NOT NULL,
        day       DATE         NOT NULL,
        first_at  DATETIME(3)  NOT NULL,
        country   CHAR(2)      NULL,
        region    VARCHAR(3)   NULL,
        city      VARCHAR(80)  NULL,
        PRIMARY KEY (visitor, day),
        KEY visits_day (day)
    ) DEFAULT CHARSET = utf8mb4 COLLATE = utf8mb4_bin
    """,
    """
    CREATE TABLE IF NOT EXISTS searches (
        id        BIGINT UNSIGNED NOT NULL AUTO_INCREMENT,
        visitor   VARCHAR(64)  NOT NULL,
        day       DATE         NOT NULL,
        at        DATETIME(3)  NOT NULL,
        kind      VARCHAR(16)  NOT NULL,
        query     VARCHAR(200) NOT NULL,
        ok        BOOLEAN      NOT NULL,
        species   VARCHAR(32)  NULL,
        gene      VARCHAR(64)  NULL,
        error     VARCHAR(64)  NULL,
        message   VARCHAR(500) NULL,
        engine    VARCHAR(16)  NULL,
        PRIMARY KEY (id),
        KEY searches_day (day)
    ) DEFAULT CHARSET = utf8mb4 COLLATE = utf8mb4_bin
    """,
)

# The primary key (visitor, day) is what keeps a visit "once per visitor per day" when two
# tabs open at the same moment: the second insert becomes the update below, which changes a
# row only while it has no place. So the place is set once, by the day's first load that has
# one — usually the first load, and then a later load from somewhere else changes nothing.
# `country` is assigned last: MySQL applies these left to right, and each IF must still see
# the country the row had before this statement.
INSERT_VISIT = """
    INSERT INTO visits (visitor, day, first_at, country, region, city)
    VALUES (%s, %s, %s, %s, %s, %s)
    ON DUPLICATE KEY UPDATE
        region  = IF(country IS NULL, %s, region),
        city    = IF(country IS NULL, %s, city),
        country = IF(country IS NULL, %s, country)
"""

INSERT_SEARCH = (f"INSERT INTO searches ({', '.join(SEARCH_COLUMNS)}) "
                 f"VALUES ({', '.join(['%s'] * len(SEARCH_COLUMNS))})")

_LOCAL = frozenset({"localhost", "127.0.0.1", "::1"})


def _tls(host: str) -> Optional[ssl.SSLContext]:
    """How the connection is encrypted, from MYSQL_SSL (and MYSQL_SSL_CA).

    off     no TLS. The default for a database on this machine.
    on      encrypted, the server's certificate not checked. The default everywhere else:
            most MySQL services sign their certificate with a CA of their own.
    verify  encrypted, and the certificate must be valid for the host: against MYSQL_SSL_CA
            (the CA certificate, as PEM text) when that is set, else the system's CAs.
            Setting MYSQL_SSL_CA alone means this.
    """
    ca = os.environ.get("MYSQL_SSL_CA", "").strip().replace("\\n", "\n")
    mode = os.environ.get("MYSQL_SSL", "").strip().lower()
    mode = mode or ("verify" if ca else "off" if host in _LOCAL else "on")
    if mode == "off":
        return None
    if mode == "verify":
        return ssl.create_default_context(cadata=ca or None)
    if mode != "on":
        raise ValueError(f"MYSQL_SSL must be off, on or verify, not {mode!r}")
    ctx = ssl.create_default_context()
    ctx.check_hostname = False
    ctx.verify_mode = ssl.CERT_NONE
    return ctx


def settings() -> Optional[dict]:
    """Where the database is, from MYSQL_URL; None when tracking is not configured.

    MYSQL_URL is mysql://user:password@host:3306/database. A character in the user name or
    password that a URL reserves (@ : / ? #) is percent-encoded.
    """
    url = os.environ.get("MYSQL_URL", "").strip()
    if not url:
        return None
    u = urlsplit(url)
    database = unquote(u.path.lstrip("/"))
    if u.scheme != "mysql" or not u.hostname or not database:
        raise ValueError("MYSQL_URL must look like mysql://user:password@host:3306/database")
    return {
        "host": u.hostname, "port": u.port or 3306,
        "user": unquote(u.username or ""), "password": unquote(u.password or ""),
        "database": database, "ssl": _tls(u.hostname),
    }


# One connection per warm function instance, opened on the first event. A connection serves
# one statement at a time and requests are handled on several threads, hence the lock.
_conn = None
_ready = False
_lock = threading.Lock()


def _connection():
    """The open connection, or None when tracking is not configured for this deployment."""
    global _conn, _ready
    where = settings()
    if where is None:
        return None
    if _conn is not None:
        try:
            _conn.ping()
        except Exception:   # noqa: BLE001 — dropped while the instance sat idle: open another
            _conn = None
    if _conn is None:
        import pymysql   # imported late: unconfigured deployments never need it
        _conn = pymysql.connect(**where, charset="utf8mb4", autocommit=True,
                                connect_timeout=3, read_timeout=5, write_timeout=5)
    if not _ready:
        try:
            with _conn.cursor() as cur:
                for table in SCHEMA:
                    cur.execute(table)
            _ready = True
        except Exception:   # noqa: BLE001 — a user without CREATE can still write to tables that exist
            log.exception("usage tables not ensured; will retry")
    return _conn


def record(ev: Union[Visit, Search], now: datetime, place: Optional[dict] = None) -> None:
    with _lock:
        conn = _connection()
        if conn is None:
            return
        with conn.cursor() as cur:
            if isinstance(ev, Visit):
                place = place or {}
                country, region, city = place.get("country"), place.get("region"), place.get("city")
                cur.execute(INSERT_VISIT, (ev.visitor, eastern_day(now), utc(now),
                                           country, region, city, region, city, country))
            else:
                row = search_row(ev, now)
                cur.execute(INSERT_SEARCH, tuple(row[c] for c in SEARCH_COLUMNS))


app = FastAPI(title="TransPrimer usage tracking", docs_url=None, redoc_url=None, openapi_url=None)


@app.post("/track", status_code=204)
def track(ev: Annotated[Event, Body()], request: Request) -> Response:
    try:
        record(ev, datetime.now(timezone.utc), place_of(request.headers))
    except Exception:   # noqa: BLE001 — a lost record is acceptable; a failing page is not
        log.exception("usage record not stored")
    return Response(status_code=204)
