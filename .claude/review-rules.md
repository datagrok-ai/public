# Review rules

Facts a reviewer checks in a change to this repo and no tool checks. A broken rule is a note that quotes the rule.

## Security

- JS/TS plugins do not call raw `fetch(` against Datagrok server URLs: `grok.dapi.*` for server calls, `grok.dapi.fetchProxy()` for external URLs.
- Do not set `innerHTML` with user data: use `ui.divText()` or `textContent`.

## Other

- Files ending in `.g.ts` or `.api.g.ts` are generated (`grok api`, `grok build`): they change through the generator, never by hand.
- A library generated from another changes in the same commit (the pairs are in `CLAUDE.md`, "Libraries").
- A new public JS API member ships with an `ApiTests` test and, if it represents a new feature or important option, an `ApiSamples` sample linked from its JSDoc; its shape and name follow `js-api/CONVENTIONS.md`.
- A sizable feature or bug fix to a plugin has a one-line entry under `## v.next` in that plugin's `CHANGELOG.md`, and the entry says what the change does; a `core` issue is written `core#NNN:` with no link (`.claude/rules/code-style.md`, section 7).
- Tests wait for the event or state, never a fixed wait (`delay(...)`, a `setTimeout` sleep): `waitUntil`, `waitUntilAsync` and `settled(viewer)` from `@datagrok-libraries/test`, not a new `awaitCheck` (it checks late and gives up after 500 ms).
- Never mock `grok.dapi.*`, the HTTP layer, or the database in integration tests.
- Always clean up server-side state created during tests (`after` / `finally`).
- A published package carries `"repository": {"type": "git", "url": "https://github.com/datagrok-ai/public.git"}`; a new package's first version is published by hand (`.github/NPM_TRUSTED_PUBLISHING.md`).
