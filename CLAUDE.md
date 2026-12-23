# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

This is the **Datagrok public repository** - the open-source monorepo for the Datagrok data analytics and visualization platform. It contains the JavaScript/TypeScript API, shared libraries, CLI tools, and 76+ extension packages.

## Repository Structure

```
public/
├── js-api/          # Core JavaScript/TypeScript API (datagrok-api)
├── libraries/       # Shared TypeScript libraries (@datagrok-libraries/*)
├── packages/        # Extension packages (viewers, connectors, scientific tools)
├── tools/           # CLI tool "grok" (datagrok-tools)
├── python-api/      # Python API bindings
├── docker/          # Docker deployment configs
├── environments/    # Environment configurations
└── misc/            # ESLint config, utilities
```

## js-api (datagrok-api)

The core TypeScript API providing bindings to the Datagrok Dart backend. Packages import three namespaces:

- **`grok`** - High-level APIs: shell, functions, events, data operations, server API, AI
- **`ui`** - UI components: elements, dialogs, inputs, menus, viewers
- **`DG`** (from `datagrok-api/dg`) - Re-exports all types, constants, and classes

Key modules in `js-api/src/`: `dataframe.ts` (DataFrame, Column, BitSet), `entities.ts` (User, Project, Package), `widgets.ts` (Dialog, Menu, InputBase), `viewer.ts`, `grid.ts`, `dapi.ts` (server HTTP API), `shell.ts`, `functions.ts`, `events.ts`, `const.ts` (enums).

Files ending in `.g.ts` or `.api.g.ts` are auto-generated from the Dart codebase — do not edit manually.

## Libraries (@datagrok-libraries/*)

Reusable TypeScript libraries published under `@datagrok-libraries` scope in `libraries/`:

| Library | Purpose |
|---------|---------|
| **bio** | Macromolecule & Molecule3D data support |
| **chem-meta** | RDKit JS API, molfile parsing |
| **compute-api** | Compute global API |
| **compute-utils** | Compute-related utilities |
| **cruddy** | CRUD app framework |
| **db-explorer** | Database exploration |
| **math** | High-performance computation |
| **ml** | Machine learning utilities |
| **statistics** | Statistics & aggregation |
| **utils** | Common utilities (hashing, encoding) |

**A library generated from another changes in the same commit.** CI builds and tests only the libraries a change
touches, so a file generated from another library's sources goes stale silently and breaks the next pull request
that touches its own library, not the one that caused it. Known pairs:

| Change to | Regenerate | With |
|---|---|---|
| `libraries/u2` or `libraries/ems`, whenever their `manifest.json` changes (components, kinds, gestures, styling) | `libraries/bdd/bindings/common/u2-kinds.g.ts` | `npm run manifest` in `libraries/u2` or `libraries/ems`: it rewrites both, and their `npm run build` fails while either is stale |

Commit the regenerated file with the change that caused it, never in a later one.

## Tools (datagrok-tools / `grok` CLI)

The `grok` CLI manages the full package lifecycle: `grok create`, `grok publish`, `grok test`, `grok link`, `grok check`, `grok api`. Install via `npm install -g datagrok-tools` or link locally from `tools/`.

Server config is stored in `~/.grok/config.yaml`.

### Managing a running Datagrok server — use `grok s`

For any task that creates, updates, shares, or inspects entities on a running server
(users, groups, connections, queries, scripts, packages, files, function calls, raw
API), use `grok s` — **not** Playwright / Selenium / hand-written HTTP. It hits the
public REST API directly, is idempotent, and scripts cleanly from the shell.

Quick orientation:

```bash
grok s users list                                    # list entities
grok s groups get Admins --output json               # introspect the JSON shape
grok s users save --json user.json                   # create / update from JSON
grok s groups add-members Chemists alice bob         # membership (idempotent)
grok s shares add "Me:MyConn" Chemists --access Edit # sharing
grok s functions run 'Chem:smilesToMw("CCO")'        # call a function
grok s packages install Chem Bio                     # install latest plugins from the registry
grok s raw GET /api/users/current                    # any endpoint
```

Full reference with JSON shapes, batch operations, and scripting patterns:
[`tools/GROK_S.md`](tools/GROK_S.md).

## Issues and references

Tickets are GitHub issues: [datagrok-ai/public](https://github.com/datagrok-ai/public/issues)
for JS API, plugins, libraries, tools, help and every client request; `datagrok-ai/core` (private)
for the platform itself. A ticket goes to the repo whose code it changes. Old `GROK-NNNNN` keys
are read-only Jira history; leave them as they are.

| Where | Issue in this repo | Issue in `core` |
|---|---|---|
| Commit header (max 70 chars) | `#4256: Scope: what was done` | `Scope: what was done`, body `Refs datagrok-ai/core#707` |
| Branch | `claude/public-4256` | `claude/core-707` (same name in both repos) |
| PR body | `Closes #4256` | `Closes datagrok-ai/core#707` |
| Changelog bullet | `.claude/rules/code-style.md`, section 7 | the same |

Write a PR description with these lines (`gh pr create --body` does not add the template for you):

- `**Summary:**` what changed and why
- `**Issue:**` `Closes #N`, `Closes datagrok-ai/<repo>#N` for another repo, or `none`
- `**Tested:**` what you ran or added
- `**Goes with:**` the related PR in another repo, if there is one
- `**Risk:**` what could go wrong and how to roll back, if it matters

Use `gh issue view|list|comment|close|edit -R datagrok-ai/public` and
`gh search issues --owner datagrok-ai`.

## Publishing to npm

Everything published from this repo (`datagrok-api`, `datagrok-tools`,
`@datagrok-libraries/*`, `@datagrok-misc/*`, `@datagrok/*`) authenticates with
OIDC trusted publishing and ships npm provenance. There is no npm token in CI.

Two consequences when adding or moving a package:

- `package.json` must carry `"repository": { "type": "git", "url": "https://github.com/datagrok-ai/public.git" }`
  — provenance rejects a publish whose repository does not match.
- A new package's first version is published **by hand**, then enrolled with
  `npm trust`, before merging. CI publishes every version after that.

Manual and bulk-enrollment script:
[`.github/NPM_TRUSTED_PUBLISHING.md`](.github/NPM_TRUSTED_PUBLISHING.md).

## Code Style

- 2-space indentation
- Single quotes for strings
- Semicolons required
- TypeScript strict mode
- File naming: kebab-case (`my-component.ts`)
- Package naming: letters, numbers, underscores, hyphens
- Semantic versioning: `X.Y.Z` or `X.Y.Z-rc` or `X.Y.Z-rc.N`
- Never edit `.g.ts` or `.api.g.ts` files (auto-generated by `grok api`)

## Before Implementing

Before creating or adding any package artifact, check `.claude/skills/` for a matching skill and follow it.

When building UI components (viewers, file viewers, dialogs, layouts), use the `/ui` skill for authoritative guidelines.
