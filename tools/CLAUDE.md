# CLAUDE.md

## Overview

This is **datagrok-tools**, a CLI utility for creating, validating, testing, and publishing packages to Datagrok. The tool is distributed as `grok` command globally via npm.

## Build Notes

The build process uses Babel with `@babel/preset-typescript` to transpile TypeScript files from `bin/` to `bin/` (in-place). `.ts` source and `.js` output coexist in the same `bin/` directory -- `grok.js` requires the transpiled `.js` files, not the `.ts` sources. After editing any `.ts` file, you must run `npm run build` before testing.

## Code Architecture

### Command Structure (`bin/commands/`)

The CLI uses a modular command pattern. Each command is a separate module that:
- Exports a default function taking `argv` (parsed arguments)
- Returns `boolean` (true for success, false for failure)
- Is imported and mapped in `bin/grok.js`

**Available commands:**
- `config.ts` - Manage server configuration (`~/.grok/config.yaml`)
- `create.ts` - Create new packages from templates
- `add.ts` - Add entities (functions, scripts, queries, etc.) to packages
- `publish.ts` - Upload and deploy packages to Datagrok servers
- `check.ts` - Validate package structure, signatures, imports
- `build.ts` - Build one package or recursively build all packages in a directory
- `test.ts` - Run Puppeteer-based tests for a single package
- `test-all.ts` - Run tests across multiple packages
- `stress-tests.ts` - Run stress tests (must be run from ApiTests package)
- `api.ts` - Auto-generate TypeScript wrappers for scripts/queries
- `server.ts` - Manage and inspect a running Datagrok server (`grok server` / `grok s`)
- `link.ts` - Link libraries for plugin development
- `claude.ts` - Launch a Dockerized dev environment with Datagrok + Claude Code
- `migrate.ts` - Update legacy packages
- `init.ts` - Apply configuration to existing packages
- `src.ts` - Git recipes across the repos of the datagrok umbrella (`grok src`)

The commands `api`, `check`, `link`, `publish`, and `test` support the `--all` flag to run recursively across all packages in the current directory.

### Template System

**Package Templates** (`package-template/`)
- Supports TypeScript (default) and JavaScript packages
- Uses placeholder replacement: `#{PACKAGE_NAME}`, `#{PACKAGE_NAME_LOWERCASE}`, `#{CURRENT_DATE}`, etc.
- Includes webpack config, tsconfig, package.json, and optional IDE/ESLint configs

**Entity Templates** (`entity-template/`)
Supports 8 entity types:
- Code: `function`, `app`, `script`, `detector`, `view`, `viewer`
- Data: `connection`, `query`
- Test template with `package-test.ts`

**Script Templates** (`script-template/`)
Language-specific templates for: JavaScript, Node.js, Python, R, Julia, Octave

### Utilities (`bin/utils/`)

**utils.ts** - Core utilities:
- Case converters: `kebabToCamelCase()`, `camelCaseToKebab()`, `spaceToCamelCase()`
- Validators: `isPackageDir()`, `isValidCron()`, `isEmpty()`
- Template placeholder replacement system
- Constants: `scriptLangExtMap`, `cacheValues`, `propertyTypes`

**test-utils.ts** - Testing infrastructure:
- Puppeteer browser automation: `getBrowserPage()`
- Authentication: `getToken()`, `getDevKey()`
- Test loading and CSV export utilities

**color-utils.ts** - Console styling: `error()`, `warn()`, `success()`, `info()`

**func-generation.ts** - Auto-generates TypeScript wrappers with type signatures

**ent-helpers.ts** - User-friendly help messages for entity types

### Validation System (`bin/validators/`)

**check.ts** (~695 lines) performs comprehensive validation:
- Function signatures match implementation
- Imports match webpack externals (prevent bundle bloat)
- Package.json structure and fields
- CHANGELOG.md format and version matching
- Script naming conventions (alphanumeric only)
- Parameter validation (types, names, optional/nullable)
- Cache and cron schedule validation

**config-validator.ts** validates `~/.grok/config.yaml`:
- Checks for required fields (default server, servers object, URLs, keys)
- Returns structured result: `{value: boolean, message: string, warnings: string[]}`

### Publishing Workflow

The `publish` command executes these steps:
1. Gather files using `ignore-walk` (respects .npmignore/.gitignore/.grokignore)
2. Run validation checks (signatures, imports, package.json, changelog)
3. Process environment variables in `/connections/*.json` files (replace `${VAR}`)
4. **Process Docker images** (see below)
5. Create ZIP archive with archiver-promise (includes `image.json` metadata per container)
6. Upload to server: `POST ${host}/packages/dev/${packageName}` with `Authorization: Dev ${devKey}`
   (older servers only know `POST ${host}/packages/dev/${devKey}/${packageName}`; `devKeyFetch` in
   `bin/utils/dev-key.ts` falls back to it on 404/401)

**Key flags:**
- `--debug` (default) - Package visible only to developer
- `--release` - Public package
- `--build` / `--rebuild` - Control webpack bundling
- `--skip-check` - Skip validation
- `--rebuild-docker` - Force rebuild Docker images locally before pushing to registry
- `--skip-docker-rebuild` - Skip auto-rebuild even when dockerfile folder has changed

### Docker Image Handling in `publish`

Implemented in `bin/commands/publish.ts` (`processDockerImages()`, `discoverDockerfiles()`).

When a package has a `dockerfiles/` directory, `grok publish` automatically manages Docker images:

1. **Discovery** — scans `dockerfiles/` for subdirectories containing a `Dockerfile`. Image name = `<packageName>-<folderName>`.
2. **Change detection** — computes SHA256 of the entire dockerfile directory. If the hash differs from what the server has, rebuilds automatically (unless `--skip-docker-rebuild`).
3. **Build** — `docker build --platform linux/amd64` (always cross-compiled for linux/amd64).
4. **Registry** — tags and pushes to configured Docker registry if one is set.
5. **Metadata** — writes `image.json` into the ZIP for each container so the server knows which image to use.
6. **Fallback** — if a local build isn't available, queries the server for a compatible pre-built image.

**Practical implication:** editing any file inside `dockerfiles/<name>/` will cause `grok publish` to rebuild that container image on the next publish, without needing `--rebuild-docker`.

**Publish traps:**
- `grok publish` runs `npm run build` / `pnpm run build` itself (`buildPackage`); `--skip-check`
  only skips checks, and `--rebuild` skips the local build rather than forcing one.
- With no local image and a transient error on the fallback lookup, CLI <= 6.5.10 published
  `image: null` and the container went to `error`; 6.5.11+ builds instead.
- A republish renames a package's containers to `<name>_1`.
- Outside the pnpm workspace, a fresh `npm install` in a package may pull ts-loader 9.6.x /
  webpack 5.109, which cannot resolve `datagrok-api/*` (tsc can); reuse a known-good
  `node_modules` (ts-loader 9.5.7 / webpack 5.106) and junction `node_modules/datagrok-api` to a
  built js-api (`cmd /c mklink /J`).
- Long publishes outlive a 10-minute agent tool limit; run them detached and poll a log.

### Testing Framework

Tests use Puppeteer for headless browser automation:

**Test execution flow:**
1. Build package (skip with `--skip-build`)
2. Publish package (skip with `--skip-publish`)
3. Load test list from `package-test.ts`
4. Launch Puppeteer browser
5. Execute tests with optional recording (`--record`) or GUI mode (`--gui`)
6. Report results (console, CSV with `--csv`, or submit with `--report`)

**Important flags:**
- `--gui` - Visual debugging (headless=false)
- `--verbose` - Detailed test output
- `--catchUnhandled` - Catch unhandled exceptions
- `--debug` - Debug breakpoints (requires `--gui`)

### `grok build` Command

A front for Turborepo inside the `public/` pnpm workspace (`pnpm exec turbo run build ...`), never prompting:
- `grok build` (from a package directory): the package and everything it depends on, in dependency order, cached
- `grok build --all`: the whole workspace; `grok build --affected`: everything the diff against `origin/master` touches
- `--typecheck` adds the type-check task; `--filter <turbo filter>`; `--parallel N` (default 3); `--force` ignores the cache
- Outside a workspace it explains that `pnpm run build` / `npm run build` in the package is the way

### `grok claude` Command

Launches a full Dockerized development environment with Datagrok + Claude Code. The compose configuration is embedded in `claude.ts` — no external files needed.

```bash
grok claude <project>                      # Create worktree + start containers + launch Claude
grok claude <project> --in-place           # Use current directory (no worktree)
grok claude <project> --keep               # Leave containers running on exit
grok claude <project> --version 1.22.0     # Pin Datagrok version
grok claude <project> --profile full       # Include spawner, JKG, demo DBs
grok claude <project> --profile scripting  # Include the Python and R kernel gateways
grok claude <project> --port 8080          # Fix Datagrok port (default: random free port)
grok claude <project> --prompt "fix bug"   # Pass prompt to Claude Code (-p flag)
grok claude destroy <project>              # Tear down containers + worktree + temp files
grok claude destroy-all                    # Destroy all known projects
```

**Project name restrictions:** `master` and `main` are rejected.

**Lifecycle:**
1. Creates git worktree at `~/pkg-worktrees/<project>` (unless `--in-place` or not in a git repo)
2. Writes `docker-compose.yaml` + `.env` + optional `docker-compose.override.yaml` to `$TMPDIR/dg-pkg-<project>`
3. Runs `docker compose up -d --wait`
4. Detects Claude working directory based on repo type (see below)
5. Launches `claude --dangerously-skip-permissions` inside the `tools-dev` container
6. On exit: stops containers (unless `--keep`)

**Version resolution:** `--version` flag > `bleeding-edge` (if inside public repo) > `latest`

**Compose services (embedded template):**
- Always started: `postgres` (pgvector:pg17), `rabbitmq`, `grok_pipe`, `datagrok`, `grok_connect`, `tools-dev`
- Profile `full`: adds `grok_spawner`
- Profile `scripting`/`full`: adds the `jkg_python` and `jkg_r` kernel gateways
- Profile `demo`/`full`: adds `world`, `test_db`, `northwind` demo databases

**Note:** The embedded template in `claude.ts` differs from `.devcontainer/docker-compose.yaml`:
- Embedded uses separate version vars per service (`DATAGROK_VERSION`, `GROK_CONNECT_VERSION`, `GROK_SPAWNER_VERSION`, `JKG_VERSION`, `TOOLS_DEV_VERSION`); `.devcontainer/` uses a single `DG_VERSION` for all
- Embedded mounts workspace at `/workspace/repo`; `.devcontainer/` mounts at `/workspace`
- Embedded has `grok_connect` always-on (no profile); `.devcontainer/` puts it under `profiles: ["full"]`
- Embedded uses `grok_pipe:latest`; `.devcontainer/` uses `grok_pipe:${DG_VERSION}`
- Embedded doesn't mount `~/.grok` from host; `.devcontainer/` does

**Host config override:** If `~/.claude` (or `CLAUDE_HOME`) is found on the host, a `docker-compose.override.yaml` is generated to bind-mount it into the container. Also mounts `~/.claude.json` if present.

**Working directory detection inside container:**
- Public repo root (has `js-api/`): `/workspace/repo`
- Monorepo (has `public/js-api/`): `/workspace/repo/public`
- External repo: `/workspace/datagrok/packages/<folder-name>` (waits up to 600s for entrypoint to clone public repo)

#### tools-dev Container (`Dockerfile.pkg_dev`)

Based on `node:22-bookworm-slim`. Pre-installed:
- Google Chrome stable (for Puppeteer), Playwright + Chromium
- `datagrok-tools` (grok CLI) and `@anthropic-ai/claude-code` (global npm)
- git, curl, jq, docker CLI
- Runs as `node` user (UID 1000, added to `docker` group)

#### Entrypoint (`entrypoint.sh`)

1. **Repo detection:** checks if `/workspace/repo` is the public repo (has `.git` + `js-api/`) or monorepo (`public/js-api/`)
2. **Auto-clone:** if workspace is not the public repo, sparse-clones it to `$DG_PUBLIC_DIR` (default `/workspace/datagrok`) — excludes `docker/`, `environments/`, `python-api/`, etc. for speed. Branch resolved as: `DG_PUBLIC_BRANCH` > `DG_VERSION` mapped to branch > `master` fallback
3. **Workspace linking:** for non-public repos, symlinks `/workspace/repo` into the cloned repo's `packages/` dir and links `.claude`/`CLAUDE.md` at `/workspace/` for context discovery
4. **Grok config:** auto-creates `~/.grok/config.yaml` pointing to `http://datagrok:8080/api` with the developer key from `DG_ADMIN_DEV_KEY` (only if config doesn't already exist). `grok claude` generates that key and the admin password per project, keeps them in the project's `.env`, and rewrites the `admin` key that older images put in the config

#### Profiles

| Profile | Additional services |
|---------|-------------------|
| (none) | postgres, rabbitmq, grok_pipe, datagrok, grok_connect, tools-dev |
| `scripting` | + jkg_python, jkg_r |
| `demo` | + world, test_db, northwind |
| `full` | + grok_spawner, JKG, demo DBs |

See `.devcontainer/PACKAGES_DEV.md` for detailed usage docs, architecture diagram, MCP plugin setup (GitHub/Jira), and troubleshooting.

### `grok server` / `grok s` Command

Use `grok s` to inspect and debug a running Datagrok server from the CLI — list entities,
call functions, browse files, or hit any API endpoint. Reads config from `~/.grok/config.yaml`
(same as `grok publish`). Use `--host <alias|url>` to target a specific server.

```bash
# Create / update entities (from JSON file — supports both create and update)
grok s users save --json user.json
grok s groups save --json group.json --save-relations

# Share entities
grok s shares add "JohnDoe:MyConnection" Chemists,Admins --access Edit
grok s shares list "JohnDoe:MyConnection"      # by name or UUID; includes inherited grants

# List / count / inspect entities (--limit / --offset page, --filter is a smart filter)
grok s users list
grok s users count --filter 'status = "active"'
grok s packages list --filter "MyPlugin"       # check if a plugin is published
grok s connections list --output json
grok s functions list --filter "Chem"          # find registered functions
grok s connections get <id-or-name>
grok s connections delete <id-or-name>
# users cannot be deleted (no server API) — `grok s users block <login>` instead
grok s connections save --json conn.json --save-credentials   # create or update
grok s connections test "JohnDoe:MyConnection"                # test by id or name
grok s connections test --json conn.json                      # test a connection defined in JSON

# Call a server function
grok s functions run 'Chem:smilesToMw("ccc")'
grok s functions run 'Pkg:fn({a:5,b:22})'

# Manage packages (server pulls released versions from the package repository / npm)
grok s packages install Chem Bio PowerGrid     # install latest of each
grok s packages install Chem --version 1.14.0  # pin a version
grok s packages outdated                       # installed vs registry-latest
grok s packages update --all                   # upgrade everything outdated
grok s packages versions Chem                  # published versions + current/latest flags
grok s packages set-version Chem 1.13.0        # activate a specific version
grok s packages uninstall Chem                 # repo entry stays installable
grok s packages share Chem Chemists --access View

# Browse file storage
grok s files list "System:AppData" -r          # list files recursively
grok s files list "System:AppData/MyPlugin"

# Manage group membership
grok s groups add-members Admins alice bob              # add two users (non-admin)
grok s groups add-members Admins alice --admin          # add as admin (flips if already member)
grok s groups add-members Admins alice --user           # force personal-group lookup
grok s groups remove-members Admins alice bob           # remove members
grok s groups list-members Admins                       # all members
grok s groups list-members Admins --admin               # admin members only
grok s groups list-members Admins --no-admin            # non-admin members only
grok s groups list-memberships alice                    # groups alice belongs to

# Domain schemas and their rows (entity-mapped domain tables)
grok s domains list                            # registered schemas; `list grit` lists its tables
grok s domains get grit.issue                  # a table's columns (`get grit` = manifest, `get grit.issue <id>` = one row)
grok s domains query grit.issue --filter 'status = "open"' --sort '!created_on' --limit 20
grok s domains insert grit.issue title="Crash" status=open
grok s domains upload grit.issue ./issues.csv --upsert
grok s domains grant grit.issue Chemists --access Edit
grok s domains apply myschema --json schema.json --dry-run   # user-managed schema DDL

# Hit any API endpoint directly (API-relative path; a leading /api is accepted; exit 1 on failure)
grok s raw GET /users/current
grok s raw GET /packages/dev/MyPlugin
grok s raw POST /public/v1/functions/Sin/call --data '{"x": 1}'

# Fields of an entity type (registry record + a live sample)
grok s describe connections

# Target a specific server
grok s users list --host dev
grok s users list --host "https://my.datagrok.ai/api"

# Output formats: table (default), json, csv, quiet (IDs only)
grok s packages list --output json
grok s users list --output quiet | xargs ...   # pipe IDs
```

**Windows Git Bash:** prefix raw paths with `MSYS_NO_PATHCONV=1` to prevent POSIX→Windows
path conversion: `MSYS_NO_PATHCONV=1 grok s raw GET /users/current`

**Tests:** `npm run test:server` (unit, mocked client) and `HOST=<alias> npm run test:integration`
(a live server; read-only apart from a `files.put` round trip).

**Implementation:** `bin/commands/server.ts`, `bin/utils/node-dapi.ts` (Node.js REST client),
`bin/utils/server-output.ts` (formatters). The Node.js dapi bypasses the Dart interop layer
and calls `/public/v1/` endpoints directly — same approach as the Python CLI.

## Key Patterns and Conventions

### Naming Conventions

**Package names:** Letters, numbers, underscores, hyphens only (`^([A-Za-z\-_\d])+$`)
**Entity names:** Start with letter, alphanumeric thereafter (`^([A-Za-z])+([A-Za-z\d])*$`)
**Developer keys:** Alphanumeric + hyphens (`^([A-Za-z\d-])+$`)

### Versioning

Semantic versioning enforced: `X.Y.Z` or `X.Y.Z-rc` or `X.Y.Z-rc.N`

CHANGELOG.md format:
```markdown
## X.Y.Z (YYYY-MM-DD | WIP)
```

Latest version in CHANGELOG must match package.json version (enforced for packages v1.0+).

### Function Metadata Pattern

Functions use JSDoc-style metadata comments:
```javascript
//name: functionName
//description: What it does
//input: type paramName {optional: true, nullable: true}
//output: type returnName
//meta.role: panel | viewer | app
//meta.cache: global | session | client | none
//meta.invalidateOn: 0 */5 * * * * (cron schedule)
```

### Environment Variable Substitution

Connection files (`/connections/*.json`) support `${VAR_NAME}` placeholders, replaced at publish time with environment variables.

### Configuration File

Location: `~/.grok/config.yaml`

Structure:
```yaml
default: 'public'
servers:
  public:
    url: 'https://public.datagrok.ai/api'
    key: 'developer-key-here'
  dev:
    url: 'https://dev.datagrok.ai/api'
    key: ''
```

## File References

When working with commands, key entry points are:
- `bin/grok.js` - Main CLI router
- `bin/commands/<command>.ts` - Individual command implementations
- `bin/utils/utils.ts` - Core utility functions
- `bin/validators/check.ts` - Package validation logic

When modifying templates:
- `package-template/` - Full package scaffolding
- `entity-template/` - Individual entity templates
- `script-template/` - Language-specific script templates
