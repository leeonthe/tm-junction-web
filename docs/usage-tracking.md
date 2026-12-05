# Usage tracking

TransPrimer records two things: who visited each day (and from where), and which genes or
accessions were searched. Code: [`web/src/lib/track.ts`](../web/src/lib/track.ts) (browser) and
[`web/api/_track.py`](../web/api/_track.py) (the `/api/track` endpoint).

## Turning it on

Set these on the Vercel project (web), then redeploy:

| Variable | Value |
|---|---|
| `MYSQL_URL` | the MySQL database: `mysql://user:password@host:3306/database` |
| `MYSQL_SSL` | optional: `off`, `on` or `verify` (below) |
| `MYSQL_SSL_CA` | optional: the server's CA certificate as PEM text; setting it means `verify` |

A character in the user name or password that a URL reserves (`@ : / ? #`) is
percent-encoded: `p@ss` is written `p%40ss`.

`MYSQL_SSL` says how the connection is encrypted:

| Value | Meaning |
|---|---|
| `on` | Encrypted; the server's certificate is not checked. The default for any host other than this machine. |
| `verify` | Encrypted, and the certificate must be valid for the host: against `MYSQL_SSL_CA` when set, otherwise against the system's certificate authorities. |
| `off` | Not encrypted. The default for `localhost`. |

The server must accept connections from the internet: Vercel's functions have no fixed
address. The database user needs `INSERT` and `UPDATE` on the two tables. With `CREATE` as
well, the first event creates them; without it, create them once by hand from the
statements in `SCHEMA` in [`web/api/_track.py`](../web/api/_track.py).

The page posts events to its own `/api/track`. A deployment that serves the page and the
API from different origins has no such route: it serves the tracker from the API (the
Azure deployment adds it to the engine's Function App) and builds the page with
`VITE_TRACK_URL` set to that address, the API's URL followed by `/track`. Places are
recorded only on Vercel, which supplies them.

Without `MYSQL_URL` the endpoint accepts events and stores nothing. Local dev servers
never send events; only production builds do. Automated browsers and crawlers are skipped.

The usage dashboard (the `transprimerDB` repository) reads the same two tables with the
same three variables.

## What is stored

A visitor is a random id kept in the browser's `localStorage` (`tmj.visitor`). It marks a
browser, not a person. `day` is the date in Eastern time (`America/New_York`); `at` and
`first_at` are UTC, in `DATETIME` columns. A value that does not apply is `NULL`. Text
compares byte for byte (`utf8mb4_bin`), so `Gapdh` and `GAPDH` are two genes.

**`visits`**: one row per visitor per day. The primary key is `(visitor, day)`.

| visitor | day | first_at | country | region | city |
|---|---|---|---|---|---|
| `cd2b89e9-…` | `2026-11-19` | `2026-11-19 16:06:16.000` | `US` | `MD` | `Baltimore` |

- `country`, `region` and `city` are where the visitor was that day: an ISO country code,
  the region code within it (a US state, a province) and a city name. They come from the
  day's first page load that had a place, and a later load from somewhere else does not
  change them.
- They are Vercel's lookup of the caller's IP address (the `x-vercel-ip-*` request headers).
  The IP address itself is not stored.
- The place is an estimate. A VPN reports the VPN's city; a campus network usually reports
  the campus.
- Any of the three can be `NULL`: Vercel does not always know the city, and a visit recorded
  before places were stored (they have been since December 2026), or by a copy of the site
  not served by Vercel, has none.

**`searches`**: one row per search the user started. `id` numbers them in the order stored.

| visitor | day | at | kind | query | ok | species | gene | error | message | engine |
|---|---|---|---|---|---|---|---|---|---|---|
| `cd2b89e9-…` | `2026-11-19` | `2026-11-19 16:06:24.000` | `accession` | `NM_002046.7` | 1 | `human` | `GAPDH` | | | |
| `cd2b89e9-…` | `2026-11-19` | `2026-11-19 16:06:45.000` | `gene` | `Gapdh1x` | 0 | `fly` | | `NOT_FOUND` | `No fruit fly (Drosophila melanogaster) gene found for “Gapdh1x”.` | `same-origin` |

- `query` is what the user submitted, cut at 200 characters.
- A failed search (`ok` = 0) has no `gene`, and adds what is needed to re-run it: `error`,
  the `message` the user saw, and `engine`.
- `engine` is `configured` (the `VITE_API_URL` engine) or `same-origin` (the copy under `/api`).
- A failed accession search has no `species`: it never resolved to one.

**Counted as a search:** a gene search, an accession search, picking a transcript from the
gene's variant list, opening a shared link, and an "Existing" row in Custom sequence mode.

**Not counted:** back/forward presses, switching to a sibling transcript inside a result,
changing the excluded transcripts, and names the Custom row looks up while the user is
still typing (unless they resolve).

## Queries

Run in any MySQL client.

Visitors per day:

```sql
SELECT day, COUNT(*) AS visitors FROM visits GROUP BY day ORDER BY day DESC;
```

Visitors on one day:

```sql
SELECT COUNT(*) FROM visits WHERE day = '2026-11-19';
```

Visitors by place (a visitor seen in two cities counts in both):

```sql
SELECT country, region, city, COUNT(DISTINCT visitor) AS visitors
  FROM visits
 WHERE country IS NOT NULL
 GROUP BY country, region, city
 ORDER BY visitors DESC;
```

Returning visitors (seen on more than one day):

```sql
SELECT visitor, COUNT(*) AS days, MIN(day) AS first, MAX(day) AS last
  FROM visits
 GROUP BY visitor
HAVING days > 1
 ORDER BY days DESC;
```

Top genes, with how many different visitors searched each:

```sql
SELECT gene, species, COUNT(*) AS searches, COUNT(DISTINCT visitor) AS visitors
  FROM searches
 WHERE ok = 1
 GROUP BY gene, species
 ORDER BY visitors DESC, searches DESC
 LIMIT 50;
```

Searches by species:

```sql
SELECT species, COUNT(*) AS searches FROM searches GROUP BY species ORDER BY searches DESC;
```

Failed searches, most frequent first:

```sql
SELECT query, species, error, COUNT(*) AS times, MAX(at) AS last,
       GROUP_CONCAT(DISTINCT engine) AS engines
  FROM searches
 WHERE ok = 0
 GROUP BY query, species, error
 ORDER BY times DESC;
```

Everything one visitor searched:

```sql
SELECT * FROM searches WHERE visitor = 'cd2b89e9-…' ORDER BY at;
```

## Tests

```sh
engine/.venv/bin/python -m pytest web/api/_tests   # endpoint
cd web && npm test                                 # browser side (lib/track.test.ts)
```

The endpoint tests use a stand-in for the database. To run them against a real MySQL as
well, set `TRACK_TEST_MYSQL_URL` to a database whose name ends in `_test`; its two tables
are dropped and recreated for every test.
