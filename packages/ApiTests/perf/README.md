# Server performance: operations, journeys, specs

`grok-core perf` (in core, `tools/grok-core`) runs what is defined here against a local Datlas on a database
recreated for every run. This folder and `src/perf` hold what is measured; core holds how.

| What | Where | Used by |
|---|---|---|
| Operations: one server action each, as a user | `src/perf/operations.ts` | `perf bench --op=...`, journeys |
| Journeys: what a kind of user does in a session | `perf/journeys/<name>.yaml` | `perf stress --journeys=...` |
| Specs: a database to generate | `perf/specs/<name>.yaml` | `--spec=<name>` on any command |
| The runner | `src/perf/runner.ts` | started by grok-core, never by hand |

`grok-core perf catalog` lists all three, with where each is defined (`--json` for tools). The goals they serve
and the run for each: core, `docs/features/ops/performance-testing/README.md#goals`.

## An operation

```ts
op({
  name: 'tables.list',
  description: 'A page of 50 tables the user can see',
  async run() {
    check((await grok.dapi.tables.by(50).list()).length > 0, 'no tables');
  },
});
```

- `run` is timed. It throws when the answer is wrong: a fast wrong answer is a failure, not a good time.
- `setup` (once per user, not timed) makes what `run` needs, such as a project to open. `cleanup` removes it.
- `before` (not timed) makes what one call uses up, such as a table shared for the first time: a bench makes them all
  before its window, a journey during the user's think time. `run` gets it as its third argument.
- `ctx.api(method, path, body, auth)` calls a route the JS API has no method for (bytes go as they are, `auth`
  replaces the user's session); `ctx.socket(path)` opens a WebSocket as the user.
- What `run` creates it removes through the function it returns: that runs after the timing (in a journey, before
  the user's next step, as a real user would wait). A failed removal makes the run invalid.
- A DataFrame keeps its id: uploading one again updates the table it made. Set `df.id` anew for a new table.
- Every user runs in its own context: never use `grok.shell.user` or keep one user's entities for another.
  Name what you create with `ctx.uid(prefix)`; use `ctx.random()` for anything random, so a seed repeats a run.
- `needs: ['DBTests']` for operations that read another package; `perf` publishes ApiTests and DBTests.
- `admin: true` for what an ordinary user may not do (create a group): it runs as the stack's
  admin, with the user's names and random numbers.
- `heavy: true` for what takes seconds a call (10 million rows): `perf bench --ops=all` and `grok test` leave it
  out unless named, or in benchmark mode.

### Each operation is also a test

`src/perf/operations-tests.ts` turns the catalog into the `Perf: operations` category of `grok test`: each
operation once, setup, run with its checks, cleanup, as the user running the tests. The tests are marked
`benchmark`, so the Benchmarks job times them too. One list, two uses:

```shell
grok test --category="Perf: operations"            # does each operation still work (a server with the web client)
node --import tsx --import ./node-test-loader/register.mjs src/package-test-node.ts \
  --apiUrl=<url> --devKey=<key> --mode=functional -c "Perf: operations"   # the same, no browser
grok-core perf bench --ops=all                     # what each one costs: client, server, requests, SQL
grok-core perf coverage                            # the server routes they reach, and the ones they don't
```

The `perf` stack serves no web client, so against it use the Node runner (`src/package-test-node.ts` loads this
file too). Operations are for what the server does. Tests of what the client computes (calculated columns, the grid) stay
ordinary tests, `benchmark` when timed.

## A journey

```yaml
# perf/journeys/analyst.yaml
description: Opens a project, queries a database, uploads and saves data, shares a table
weight: 3          # how often a session is this journey, relative to the others (a long journey holds its users longer)
think: 15          # seconds between steps, on average (exponential, capped at 4x)
steps:
  - op: login.password
    chance: 0.3    # some sessions start at the login page
  - oneOf:         # one of these each session, by weight
      - op: startup.tab.returning
        weight: 8
      - op: startup.tab
        weight: 2
  - projects.list
  - op: query.table
    repeat: 2      # twice in a row
  - op: share.first
    chance: 0.2    # in one session out of five
    think: 30      # this step's own think time
```

Each virtual user plays sessions: a journey picked by weight, its steps on a schedule. A step that starts later
than planned shows up as lateness (`late_p95`). When lateness grows, the server cannot keep up with that many users.

Pressure rather than people:
- `think: 0` (or `perf stress --think=0` for every journey): each step starts when the one before ends, a closed loop.
  A step's own `think: 0` means "right after the step before", in any journey.
- `all: false`: the journey is left out of `--journeys=all`, the mix of people. `sweep` is one: the stress-marked
  package tests of the nightly sweep as operations, back to back.
- `op:<operation>` in `--journeys` (or `perf stress --ops=<a,b>`) is an operation alone, again and again, with no file.

Every journey opens like a tab. Sometimes there's a password login first, then one of two kinds of tab start:

- `startup.tab.returning` (most): the functions changed since the last visit, a new token, no package files,
  because the browser cached them.
- `startup.tab`: nothing cached, as on a first visit, in a new browser, or the day after a release.

After that, `startup.restore` loads the Browse groups the user left open. `arrive` is a journey of logins alone:
many of those at once is the morning, or everybody after a release.

The `startup.*` operations (`src/perf/startup.ts`) are what a browser tab asks the server for, in the client's order and
with its parallelism:
- the two `startup_data` requests of the login page
- the three sockets a tab holds (connectors preflight, the log, events)
- the detectors bundle in chunks of 50 packages, and the code of each package with an autostart
- the home view: notifications, the user's group, favorites
- the Browse tree: file connections, groups, favorites; the groups left open: Recent, Spaces, My stuff, Plugins

What the browser then runs (a package's `init` and autostart) isn't there; only the requests are. The two queries of
PowerPack's home view aren't there either: PowerPack isn't installed on the perf stack. `startup` is one request with
both halves, kept for its history.

The `dashboard` and `author` journeys work with a dynamic dashboard (`src/perf/dashboard.ts`): a table whose creation
script runs a Northwind query (`DbTests:PostgresByStringChoices`), reads a CSV of customers from `System:DemoFiles` and
joins them, saved with data sync, so opening it runs the query and reads the file again. `author` explores the database
(`db.schema`, `query.adhoc`), opens files, saves a dashboard and shares it, changes the query's parameter and saves it
again; `dashboard` finds one in Browse (`browse.dashboards`), opens it and changes the parameter. The join and the
viewers are the browser's work and cost the server nothing; the calls are the browser's
(core/docs/DYNAMIC_DASHBOARDS_FLOW.md).

The `idle` journey is a tab left open: its event socket, which the server closes every minute and the tab opens
again, and a session refresh now and then. Its steps take little time; they are there for what holding many open
tabs costs the server (sockets, memory, the reconnects).

## A spec

```yaml
# perf/specs/small.yaml
users: 100
groups: 8
memberships: [1, 2]      # groups per user, from-to
tables: [1, 3]           # tables per user
rows: [10, 10000]        # rows per table, on a log scale
projects: [0, 1]
projectTables: [1, 2]
sharing: {group: 0.4, allUsers: 0.05, user: 0.1}
packages:                # installed plugins, shared with All users
  count: 40
  functions: [5, 60]     # per package
  autostart: 0.2         # the share with an autostart: every tab without a cache downloads their code
  detectors: 0.55        # the share with semantic type detectors
  kb: [20, 3000]         # code per package, on a log scale
```

The plugins are synthetic (`perfplugin0`, ...): real function headers, which the server registers on publish, and code
of the given size. What grows with them is what a real install's plugins grow: the functions in the startup data, the
detectors bundle, the package files. A spec can be a file anywhere (`--spec=/path/plugins300.yaml`), so one spec at a
few package counts shows how startup scales with them. Every generated user's password is their login.

`--spec=small --seed=1` generates the same database every time (`src/perf/generate.ts`). grok-core keeps the result
as a template, reused until the spec, the seed, the generator or the database schema changes. The generated users
are `perf_user_0`, `perf_user_1`, ...; benches on a spec run as `perf_user_0` unless `--as=admin` is given.
