# Review rules

What a reviewer checks in this repo that no tool checks. A broken rule becomes a note that quotes it.

## Security

- Do not call raw `fetch(` on Datagrok server URLs. Use `grok.dapi.*` for the server and `grok.dapi.fetchProxy()` for external URLs.
- Do not put user data into `innerHTML`. Use `ui.divText()` or `textContent`.

## Other

- Do not edit generated files (`.g.ts`, `.api.g.ts`) by hand. Run `grok api` or `grok build`.
- When a library is generated from another, change both in the same commit. The pairs are in `CLAUDE.md`, "Libraries".
- A new public JS API member needs an `ApiTests` test. It also needs an `ApiSamples` sample, linked from its JSDoc, when it is a new feature or an important option. Naming and shape follow `js-api/CONVENTIONS.md`.
- A plugin feature or bug fix needs one line under `## v.next` in the plugin's `CHANGELOG.md`, and the line says what the change does. Write a `core` issue as `core#NNN:` with no link (`.claude/rules/code-style.md`, section 7).
- Tests do not wait a fixed time (`delay(...)`, a `setTimeout` sleep). Wait for the event or state with `waitUntil`, `waitUntilAsync` or `settled(viewer)` from `@datagrok-libraries/test`. Do not add new `awaitCheck` calls: it checks late and gives up after 500 ms.
- Do not mock `grok.dapi.*`, the HTTP layer or the database in integration tests.
- Delete the server-side state a test creates (`after` or `finally`).
- A published package has `"repository": {"type": "git", "url": "https://github.com/datagrok-ai/public.git"}` in `package.json`. The first version of a new package is published by hand (`.github/NPM_TRUSTED_PUBLISHING.md`).
