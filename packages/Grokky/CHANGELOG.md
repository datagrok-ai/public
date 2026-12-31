# Grokky changelog

## 1.1.6 (2026-12-31)

* Sketchers: Grokky works in the molecule and reaction sketchers open on the page, in a view, an app or a dialog (`DG.Widget.getAll()`). Its context names them first, so that a request such as "draw aspirin" goes to the open sketcher, and `list_sketchers` gives each a ref (`sk1`, ...) to pass as `widget` to the view function tools. A sketcher's own functions are used when it offers them (Chem's Crux sketchers read and edit the drawing); any other sketcher is read and set through `getMolecule` and `setMolecule`. While a sketcher is in a dialog or the current view, a short prompt such as "clear" is the sketcher's, not the platform's command. An open dialog's widgets come first in the context

## 1.1.5 (2026-12-24)

* Bedrock: `apiFormat: bedrock-converse` runs Claude behind a gateway that serves only the Converse API

## 1.1.4 (2026-12-22)

* Runtime: Calls Datagrok at the container's own API URL (in-cluster in the Helm chart) instead of the public one the browser sends

## 1.1.3 (2026-12-22)

* Dependencies: Declares `datagrok-api` `^1.28.1`, so it installs on platforms from 1.28.1
* [public#4650](https://github.com/datagrok-ai/public/issues/4650): On a 1.28.1 platform, whose `ui.markdown` ignores `sanitize`, replies, Execute plans and the SQL confirmation are parsed with the platform's marked in an inert document, keeping plain markup and web links only, so HTML or `#{...}` markup in model text runs nothing
* core#2966: Viewers skill: documents the trellis inner viewer options (`innerViewerLook` through `setOptions`)

## 1.1.2 (2026-12-21)

* [public#5054](https://github.com/datagrok-ai/public/issues/5054): Setting that prevents sending any data outside the organization
* Model credentials: Added gateway support: `baseUrl` on the Anthropic, Bedrock and Azure providers (a gateway, an API Management instance or a VPC endpoint), a query in `baseUrl` sent with every request, `header.<name>` credentials sent with every model request, `apiKeyHeader` to send the key in a gateway's own header, and `baseModel`, the model behind a gateway's alias or a deployment's own name

## 1.1.1 (2026-12-16)

* Custom provider: The baseUrl credential accepts an http endpoint, not only https
* [public#4710](https://github.com/datagrok-ai/public/issues/4710): "clear the filter" opens the Filters panel with every filter switched off
* [public#4713](https://github.com/datagrok-ai/public/issues/4713): Search: the Help tab saves new scripts to the user's account
* [public#4709](https://github.com/datagrok-ai/public/issues/4709): Voice input stops listening after two voice commands while the icon still shows recording
* Chem toolkit skill: Lists `getChemModule()`, the module of Chem's engine in effect (Crux, or RDKit in RDKit mode), instead of the RDKit-only module getter; names the chemical engine in effect where it said RDKit (the validators, cLogP, descriptors, the substructure search and filter, the chemical properties)

## 1.1.0 (2026-11-27)

* [public#4667](https://github.com/datagrok-ai/public/issues/4667): A wand suggestion opens in its own tab (Help, Execute or Query) without asking the model which one fits
* Search: Help and Execute no longer wait on browser tools that the search bar never answers
* AI panel: Restyled the chat. Blue-tint prompts, a bordered prompt box, code blocks with a header and Copy, questions as a card with clickable options, and search answers use the full width
* Search: The AI wand finds the home page's search box when PowerPack places it in the top row (no tabs)
* Grokky: Ctrl+Z undoes the columns, rows, values and viewers a request added, removed or changed
* [public#4650](https://github.com/datagrok-ai/public/issues/4650): Fixed the AI panel rendering replies as trusted HTML, so scripts in a reply ran
* Grokky: The chat keeps a reading width in a wide panel: replies on white, your prompt in a bubble that fits its text
* Grokky: Fixed "Speech recognition error: aborted" in the console when voice input stops
* Grokky: Added bringing back earlier prompts with the Up and Down arrow keys in the prompt box
* Grokky: Fixed Try again forgetting the request after a quick Stop
* Grokky: Added deleting a single chat from the history menu, with undo
* Grokky: Fixed suggestions naming the wrong column, such as an ID column in the Molecules prompts or a date in the numeric ones
* Grokky: Confirmation card shows its answer in the header
* [public#4648](https://github.com/datagrok-ai/public/issues/4648): Fixed asterisks in the Stop notice
* Grokky: Fixed voice input sending only the first word: the whole phrase is captured, shown as it is spoken, and sent after a pause
* Grokky: A prompt that fails or loses its connection says why above the prompt box, and the next prompt reconnects
* Grokky: Fixed SAVE staying active after the AI saved the project
* Grokky: Properties (F4) open on top of the AI panel instead of beside it, and the AI panel keeps its width when they close
* Grokky: Clicking the icons under the prompt box no longer takes focus from it
* Grokky: Answering the AI's question (choosing an option, clicking Submit) returns focus to the prompt box
* Grokky: Return focus to the prompt box when the AI's actions take it
* Grokky: Tool activity shows in a status strip above the prompt
* Grokky: Removed suggestions that asked a question instead of running
* Grokky: New chat (+) clears the typed prompt and attached entities
* Grokky: The assistant's question no longer blocks new prompts; Submit sends the choice as the next prompt
* Grokky: Removed the "Your administrators log your AI ..." notice under the AI panel, answers and search results
* [public#4552](https://github.com/datagrok-ai/public/issues/4552): Grokky: suggestions use an ID column (USUBJID) for categorical slots
* [public#4551](https://github.com/datagrok-ai/public/issues/4551): Grokky: AI panel hangs for good when the final answer fails to render (markdown RangeError)
* Docker: Moved the claude-runtime image to Wolfi and raised @hono/node-server to 2.x in claude-runtime and mcp-server, so both images have no known CVEs; the runtime no longer ships npm or virtualenv
* Docker: Fixed the claude-runtime container exiting at start (`exec /app/entrypoint.sh failed`) when its image is built from a Windows checkout with CRLF line endings

## 1.0.5 (2026-11-03)

* AI: Introduced per-group model credentials in the package's credentials (Plugins | Grokky | Credentials...): each user's chat runs on the key and model of their group, read by the runtime container through the platform and never sent to the browser. They are the only source: the runtime no longer takes credentials from its container's environment
* Docker: Rebuilt the claude-runtime, mcp-server and queue images; claude-runtime has setuptools 78.1.1+ in place of Debian's 66.1.1
* AI: Every completed turn is logged as an `ai-turn` usage event with its feature, status, model, tokens, cost and duration, including failed and stopped turns
* AI: Prompts moved from the `ai-request` usage events to `ai-turn-content`, logged by default, up to 2500 bytes each, with a notice in the AI panel and AI search
* AI: Added settings to turn off prompt logging and to opt in to logging responses and tool calls
* Runtime, MCP server: Updated the Node.js base images to 22.23.4 (Node.js October 2026 security release)

* AI: The assistant runs on Claude and GPT models through Anthropic, OpenRouter, OpenAI, Microsoft Azure, Amazon Bedrock, Databricks or your own Anthropic- or OpenAI-compatible endpoint; Claude subscription sign-in is not supported
* AI: The model credentials need a `model` naming the model to run, as the provider names it (e.g. `claude-sonnet-5-5`)
* AI: A turn's cost limit applies only where the AI runtime knows the model's price (OpenAI, OpenRouter, older Claude models); on Claude 5.5, Bedrock, Azure, Databricks and custom endpoints only the call limit bounds a turn
* AI: Web addresses the assistant writes as plain text, such as a documentation link, are clickable
* AI: Qwen, Kimi and Gemini models run through OpenRouter (Chat Completions) and Amazon Bedrock (Converse), and pick the matching skill more reliably
* AI: Spaces the assistant creates are real spaces, not plain projects
* AI: The assistant uses Datagrok's skills and server tools before reading the platform's source code, so non-Claude models answer with fewer steps
* AI: Deleting a project, space or file always waits for you to approve it on a confirmation card, even after you declined an earlier one
* AI: Box plots and pivot tables the assistant adds are split by the columns you asked for, and the averages and medians it reports skip missing values
* AI: On GPT models the assistant works through its skills and the view's functions instead of searching the platform's source code, and answers a question about the data without detours, in about a quarter fewer steps
* AI: Web search and web page reading now go through the free tiers of Exa, Parallel, Firecrawl and Keenable (third-party search services)
* AI: A missing or invalid API key is now reported within seconds instead of minutes, and model errors appear as errors rather than as the assistant's answer
* AI: A chat goes on after the runtime loses its agent process (killed, out of memory): the next prompt continues from the stored history
* AI: A `!command` shows exactly the command's output, without a remark the model makes before running it
* AI: Project saves now drive the platform's Save Project dialog through new dialog AI functions (`getProjectSaveInfo`, `setProjectName/Description/SaveMode/PresentationMode`, entity-list `listEntities`/`setEntityAction`/`setDataSync`; Share dialog: `getShareInfo`/`addShareGrantee`/`setShareAccess`/`setShareMessage`) — the datagrok-projects skill was rewritten around this flow, replacing hand-written `grok.dapi` saves

* AI: Fixed duplicate action execution (e.g. the same viewers added twice). Root cause: verify assertions written as bare expressions evaluated to `undefined` inside the async wrapper, reading as a failed verify with no diagnostics, and the "action did NOT take effect" gate feedback then pushed the model to redo the (already applied) action. Single-expression assertions are now auto-wrapped in a `return`, an assertion returning `undefined` reports a self-explanatory error, and the verify-gate feedback plus the datagrok-exec skill now forbid redoing state-changing actions before re-reading live state
* AI: A passing in-round-trip exec self-verify now clears the Stop gate like a standalone `datagrok_verify` pass — turns with an earlier unverified action no longer pay a pointless hidden revision after a later verify already passed
* AI: A chat reopened from the history, after a page reload too, continues its runtime session, tool results included, while the runtime still has it; otherwise its transcript (with the code each `datagrok_exec` ran) goes to the runtime with the first prompt, so "reproduce what we did" works either way
* AI: Answering an assistant question now gives immediate feedback — the Submit button disables ("Submitted") and the working spinner reappears at once instead of dead air until the next runtime event; the spinner hides while the question awaits the user
* AI: The turn watchdog no longer kills turns that are legitimately waiting on the browser — a user taking >90 s to answer an AskUserQuestion, or a long-running `datagrok_exec`, previously hit the 90 s idle kill ("The assistant stopped responding")

* AI: The system prompt now (softly) prefers a targeted widget's own quick functions for viewer-targeted requests — "zoom in to the scatter plot" resolves via `list_view_widgets` → the viewer's `zoomIn` rather than property edits or `datagrok_exec` code. Backed by new Dart-side quick commands (short names + anchored `searchPattern` regexes, surfaced through `getFunctions()`) on ten d4 viewers: scatter plot, line chart, bar chart, histogram, pie chart, box plot, density plot, PC plot, tree map, and 3D scatter plot (`zoomIn`/`zoomOut`/`resetView` where the viewer supports it, plus `xBy`/`yBy`/`colorBy`/`sizeBy`/`splitBy`/`stackBy`/`valueBy`/`categoryBy`/`aggregationType`/`chartType`/`bins` per viewer)
* AI: EVERY d4 viewer (28 types verified in a live browser sweep) now carries an `aiDescription` briefing, and the remaining interactive ones got commands too — `xBy`/`yBy` (matrix/trellis/confusion matrix), `innerViewer` (trellis), `pivotBy`/`groupBy` (pivot), `predictionBy` (ROC), `fromBy`/`toBy` (network diagram), `dateBy` (calendar), `lanesBy` (tiles), `colorBy` (sparklines, shape map), `addFilter`/`resetFilters` (filters panel), `refresh` (correlation)
* AI: Core widgets are now AI-drivable beyond dialogs/tabs/accordions — column selectors (`setColumn`), range sliders (`getRange`/`setRange`), viewer legends (`listCategories`/`selectCategory`), property grids (`getProperties`/`setProperty`), per-column filters (`resetFilter`), membership editors (`listMembers`/`addMember`/`removeMember`); plus xamgle surfaces: Browse panel tree navigation (`listNodes`/`expandNode`/`selectNode`), chemical sketcher (`getMolecule`/`setMolecule`/`clearMolecule`), console, favorites, functions widget (`searchFunctions`). Conventions documented in d4 `CLAUDE.md` "AI Integration" — key structural fact: inputs, tree nodes, tag editors, and popups are not `Widget`s, so they are projected through their host widget's `getFunctions()`

* AI: Widget-level introspection — `aiDescription` and `getFunctions()` moved from views down to the platform `Widget` (Dart d4 `Widget`, js-api `Widget`/`DartWidget`/`Viewer`; the legacy `grok_View_Get/Set_AIDescription` interop is removed in favor of the `Widget` pair), so any widget can brief the assistant; new `list_view_widgets` meta-tool returns the current view's widget tree (ref/type/briefing/function count), and `list_view_functions` / `get_view_function_result` / `call_view_function` take an optional `widget` ref to target a sub-widget; `buildWorkspaceContext()` now includes sub-widget briefings
* AI: Standard core widgets are AI-drivable — dialogs brief themselves with their title and expose `getDialogInfo` / `setInput` / `clickButton` (so the assistant can fill and confirm dialogs opened by entity commands), tab controls expose `listTabs` / `selectTab`, accordions `listPanes` / `expandPane`; open dialogs appear in `list_view_widgets` as `dlg<N>` roots even though they live outside the view's DOM subtree
* AI: Entity gallery views (Dart `DataSourceCardView` subclasses — users, groups, roles, projects, dashboards, connections, queries, scripts, dockers, packages, files, and 20+ more) ship shared AI functions from the base class (`listItems`, `searchItems`, `selectItem`, `listItemCommands`, `runItemCommand`, `refreshItems`) plus per-view briefings and extras (e.g. connection details, role membership ops, container status), all reachable through the view-function meta-tools

* AI: The grounding gate's post-answer Stop-block is now **content-aware**, after a 36-turn A/B (4 help + 2 data prompts × 3 reps × gate on/off) showed **0 of 14 blocks ever changed an answer** — the system-prompt rule makes the model read the docs in both arms, while the block doubled trivial contextual answers (2 API calls → 1, 7.6 s → 3.6 s measured) and flashed "Revising…". The block now fires only when the visible answer makes platform UI-instruction claims (click/menu/dialog/"go to"…) without a source opened this turn — the one case it was built for. `Skill` invocations now count as grounding (the prompt names skills a source of truth, yet skill-grounded answers were paying a block), and a per-turn `gates: {grounding, verify}` override supports future A/Bs without a rebuild
* AI: Context diet, measured end to end on the 52-prompt suite (`benchmark-diet-full` vs `benchmark-sonnet-clean`, 44 shared prompts): **median turn 26.6 s → 17.9 s (−33%)**, TTFT 17.9 s → 14.4 s, median cache-read per turn 92 k → 56 k, prompt prefix 27,977 → 17,637 tokens/call — at **unchanged accuracy (39/44 in both arms)**, plus 8/8 on the new `entities` category. Three levers, below
* AI: Pure small talk ("hello", "thanks", "ok") no longer arms the grounding gate. The gate block cost a full hidden revision call just to hear NO_REVISION, and past 1.2 s the panel showed "Revising…" over a greeting — with a dashboard open the panel prepends workspace context, so the check strips that block (anchored on its fixed header, fail-closed for user-typed `---`) before classifying. Measured on "hello": 2 API calls → 1, 9.3 s → 6.0 s, no revision phase
* AI: `ClaudeRuntimeClient.query()` now times out (default 120 s) instead of waiting forever when its socket or the runtime goes away; the benchmark judge also retries once so a transient judge failure cannot flip a correct answer to failed
* MCP: Collapsed the 34 datagrok MCP tools into **five domain tools** — `datagrok_functions`, `datagrok_files`, `datagrok_projects`, `datagrok_spaces`, `datagrok_platform` — each dispatching on an `op` argument, mirroring the meta-tool pattern the view functions already used. Every operation schema previously sat in the model's prompt prefix on every turn; now the description carries only the operation *names* and a call with no `op` returns that domain's full parameter schema, so nothing became undiscoverable. Measured with `dev/harness/context-probe.mjs`: **3,847 → 1,061 tokens per API call**, a 72% cut of that block
* MCP: Tool results are now compact JSON, paged (50 items, `offset`/`limit`), and capped. A result is not a one-off cost — it stays in the transcript and is re-read on every later hop of the turn, so one naive unpaged `list` used to tax the whole turn
* AI: The verify gate now reads the **`op`** to decide whether an MCP call mutated anything. With one tool per domain the tool name no longer says: `datagrok_spaces` is both `list` and `delete`. Classification stays fail-closed — an unrecognised op counts as an action, so the gate over-asks rather than letting an unverified mutation through
* Benchmark: Added an **`entities`** category (8 prompts) covering the server-side MCP surface, which the suite had no coverage of at all — the tool consolidation could have broken every server-side operation and an arm would still have reported 39/44. Their asserts read the server through `grok.dapi` rather than the view, and delete anything they create
* Benchmark: Added `dev/harness/context-probe.mjs`, which attributes the per-turn prompt prefix to its contributors by ablation. Two corrections were needed to make its numbers mean anything: the prefix is `input + cacheRead + cacheCreation` (reading `cacheRead` alone measures how the cache broke, not how much context there was), and it must be divided by `numTurns` because SDK usage is cumulative over every API call in the turn — before normalizing, thinking looked like a 2× context regression when it was really a second API call
* AI: Fixed the inlined-skill frontmatter stripper, which was written LF-only while the skills are checked in with CRLF — it matched nothing, so every inlined skill's YAML header was shipped in the system prompt on every turn
* AI: Updated the `datagrok-projects` and `datagrok-chem-toolkit` skills, which still instructed the model to call tools removed by the consolidation (`create_project`, `share_project`, `get_function`). Skills are prose and nothing type-checks them, so a test now asserts no skill names a retired tool and that every skill has a routing description
* Dev: Added `dev/mcp.mjs`, a local mcp-server container built from the working tree, so the op registry can be iterated on without an image rebuild and redeploy; `dev/check.mjs` now builds and tests the mcp-server too

* Dev: Added a headless dev loop for `claude-runtime` (`dev/`) — runtime changes no longer need an image rebuild, a browser or a Datagrok instance: `dev/runtime.mjs` runs a local container with `dist/` and `plugin/` bind-mounted; `dev/check.mjs` is one command for compile + unit tests + suite lint + a live turn
* Dev: Added `dev/harness/drive.mjs`, a fake-browser WebSocket driver that exercises the real runtime (system prompt, MCP servers, gates, revision protocol, session resume) while answering browser tool calls from a per-case stub table. Reports which tools a turn called in order, browser round-trips, the code each `datagrok_exec` ran, TTFT/total, and SDK token/cost
* Dev: Added the first unit tests for the runtime, covering the Verifier and GroundingGate state machines, the fence-aware stream filter, and help-index generation
* Benchmark: Fixed scoring defects that made runs non-comparable — a prompt failing every rep scored as *unscored* rather than failed (dropping it from the denominator); the judge saw only the last rep while latency was measured across all of them; `await` in an assert was a silent failure and an async IIFE a guaranteed false positive; an assert that threw was indistinguishable from a model failure
* Benchmark: Asserts now run after a settle delay — a Filters-panel filter applies asynchronously, so every `t.filter` assertion was previously a race
* Benchmark: `tool_activity` now carries the bare tool `name`, so assertions can check *which path* a turn took (e.g. that entities were rendered as cards rather than prose-listed)
* Benchmark: `runBenchmark(label, reps, model)` can pin every turn to one model, producing control arms for a model-routing comparison without redeploying the runtime; reports gained a per-difficulty rollup, cost-per-passed-prompt, raw assert pass rates, and a broken-assertion section
* AI: A wedged turn can no longer hang a runtime container: a watchdog bounds the silence between agent events (not the turn's length), and 90 s with nothing emitted ends the turn with a clear message and kills the agent process
* AI: Added a reaper for agent processes orphaned by a finished turn: the watchdog only covers a turn still in flight, and a wedged process could otherwise outlive the query that started it
* Benchmark: Added `dev/harness/introspect.mjs`, which evaluates one expression in a logged-in tab — the way to settle "is the assert wrong or is the model wrong?" against the live API. It immediately found two harness bugs the suite had been attributing to the model: a box-plot assert reading a non-existent `categoryColumnName` (the real properties are `categoryColumnNames` / `category1ColumnName`), and a rubric demanding the answer 1274 where the correct count is 878. `lint-suite.mjs` now warns on any rubric that hardcodes a number
* Benchmark: Added `dev/harness/run-benchmark.mjs` — drives a full arm headlessly through Playwright against a running instance (dev-key login, page-context call, progress heartbeat from the balloon feed) and writes the report into `files/benchmarks/`, so results land in the repo instead of a Downloads folder. The benchmark can't use the browserless T2 driver: its asserts read live `DG` objects that only exist in a tab
* Benchmark: A turn that streamed nothing, called no tool and reported no usage is now an **error**, not a scored failure — an on-demand container that is still booting answers instantly with nothing, and the old harness recorded that as a model regression. Runs now also block on a readiness probe before the first measured turn
* Benchmark: `runBenchmark` takes an `only` filter (comma-separated categories, difficulties, or prompt substrings) so validating a suite change or probing one tier no longer costs a full 44-prompt arm; partial runs are stamped in the report so they can't be mistaken for full ones
* Benchmark: `compareBenchmarks` is N-way (comma-separated labels) rather than pairwise — a model-routing question has at least three arms, and reading it as two diffs hides where routing landed. Adds accuracy per difficulty tier, and shows the pass mark next to each per-prompt time so an arm that got faster by quietly failing is visible
* Benchmark: Reports gained a per-category rollup and a **failure section** naming what failed and why (every-rep error / assert pass rate / judge score and reason, plus the tools the turn used) — a red cell said only *that* something failed
* Benchmark: Rewrote the suite (19 → 44 prompts, tiered trivial/standard/hard) and strengthened every assertion from an existence check to a correctness check — previously every scored prompt passed at rate 1.0 in every recorded run, so the accuracy axis carried no information. Added `dev/harness/lint-suite.mjs` to validate the suite before a run spends quota

* AI: Fixed markdown tables rendering as glued pipe-text in chat — models emit `**Section**` directly followed by `| header |` rows, which the platform's spec-strict GFM parser refuses (a table cannot interrupt a paragraph); the renderer now inserts the missing blank line before table blocks (fence-aware), in both streaming and final render. Also added a paragraph break between pre-tool and post-tool text segments ("…check those.No, there…")
* AI: Gate blocks (grounding / verification) now run a background revision instead of double-answering or flashing drafts — the streamed answer stays visible, the revision streams hidden (runtime suppresses its chunks after the block), a "Revising…" status appears only if it takes a while, and the model decides the outcome: it writes a complete replacement (swapped in atomically on `final.revision: 'replaced'`) or replies `NO_REVISION` to keep the original untouched ('kept'). Block-reasons are reframed as internal feedback (never mention/quote it — fixes the leaked "the hook feedback doesn't apply…"), backed by an "Internal feedback" system-prompt rule
* AI: Help grounding is index-first — the runtime generates `workspace/help/INDEX.md` (path + title + description + keywords per published page, from the docs frontmatter; regenerated at startup and after each workspace sync), and the system prompt + GroundingGate now prescribe Read-the-index → Read-the-page instead of grepping 500+ files; WebFetch/WebSearch and `js-api/` reads now count as grounded, and the repo's `CLAUDE.md`/`.claude`/`.kg` are excluded from staged user workspaces (a measured help-turn timeout mechanism). Targets the measured 8–33 tool round-trips per help turn (see docs/LATENCY.md)
* AI: `datagrok_exec` self-verifies — a new optional `verify: {assertion, description}` parameter runs the verification assertion in the browser right after the action code (fresh scope, same round-trip) and returns it as `verified`; a passing one satisfies the Verifier, dropping the separate `datagrok_verify` model round-trip that made 2 round-trips the floor for every action turn
* AI: Enriched all ~440 published help pages with frontmatter `keywords` (searchable synonyms and task phrases) and one-line `description`s; ~110 legacy pages got proper frontmatter with their body H1 promoted to `title`
* AI: Added a latency/accuracy benchmark harness (`docs/BENCHMARK.md`) to put numbers on every LATENCY.md lever — `Grokky:runBenchmark(label)` drives a golden prompt suite (`files/benchmark/suite.yaml`, ~20 prompts across help/visualization/analysis/codegen/multitool/query) through the real runtime pipeline, timing TTFT/total/tool-round-trips per turn, reading the SDK token/cost usage now forwarded on the `final` event, scoring each prompt (deterministic assert + Haiku judge), and downloading a JSON+Markdown report; `Grokky:compareBenchmarks(a, b)` diffs two runs into a delta table. Latency/context metrics work immediately; token/cost columns need a claude-runtime image rebuild
* AI: Prompt suggestions (empty-state cards + wand icon) now appear on any view, not only table views — the always-applicable "Anywhere" and "Code generation" blocks show from the home screen; view/column blocks still self-add when a table is open
* AI: Expanded and diversified the table-view prompt suggestions (empty state + wand menu) — added semantic blocks for sequences, 3D structures, potency (IC50/EC50/concentration), geospatial, money and free text, plus themed whole-table blocks (Visualize, Analyze & model, Time trends, Clean & transform); blocks and individual suggestions self-hide when the data lacks the required column, and a new `isDateTime` slot filter enables time-series suggestions
* AI: Ambiguous suggestions no longer make the assistant guess — parameter-dependent ones (substructure/motif search, similarity reference, calculated-column formula, custom viewer, choropleth metric, data search) now post their clarifying question straight into the chat as the assistant's reply via a new `immediateResponse` suggestion field (no AI round-trip); the user's answer then runs the task with the intent carried forward as context. "Open a demo dataset" uses a new client-side `action` field to render an inline choice block in the panel (Demographics / SPGI / curves / beer / random walk) that reads like an assistant reply; picking one removes the block, opens the table, and posts an "Opened …" note, and the block is dismissed if the user moves on to a new prompt
* AI: Views brief the assistant — new `View.aiDescription` (js-api `ViewBase`/`View`, Dart `View` with JsViewHost forwarding) carries a short what-this-view-is + which-functions-to-call note, prepended to every prompt as "About this view"; query and script editors ship one
* AI: `list_view_functions` matching is now OR-ranked (functions matching more query words rank higher) — AND-matching returned nothing for multi-word queries; a zero-match response now says how many functions the view actually has
* AI: View functions replace view AI tools — the assistant now works with the platform's `getFunctions()` (registered `DG.Func`s applicable to the view: `meta.viewType` functions, Dart view overrides, JS views via `view.jsView`) through three static meta-tools (`list_view_functions` search with ≤10 results, `get_view_function_result`, `call_view_function`), so views with hundreds of functions no longer bloat the context; `getAITools`/`AIViewTool`/`viewAIToolsProvider` are removed
* AI: Restored empty-state prompt suggestions on table views — the singleton panel now resolves suggestion cards against the live current view (was pinned to its creation view) and refreshes them on view switches
* AI: Query editor — removed the dedicated DB panel and catalog selector; the assistant now works on the query view through tools: `getQueryInfo` / `setQueryAndRun` (Dart-native) plus SQL schema exploration and test-execution tools (`list_db_*`, `get_db_table_details`, `get_sql_test_result`)
* AI: Script editor — removed the dedicated scripting panel and language selector; the assistant reads/writes the open editor via `getScriptCode` / `setScriptCode` and infers the language from the script header

* AI: The AI panel is now a single persistent assistant — switching views no longer swaps panels or resets the conversation; workspace context (current view, all open views, all tables) is rebuilt fresh on every prompt
* AI: `datagrok-exec` / `datagrok_verify` blocks run against the live current view, so code targets views Claude just opened (e.g. a joined table) instead of the view the prompt started from
* AI: Query-editor AI assistant no longer force-opens the AI panel when a query view opens — it registers and shows only on its toggle icon; it's disposed with its view
* AI: Script-generation panel became a singleton rebound to the script view whose AI icon invoked it — one scripting conversation across script views

* GROK-18695: Dependency security updates — refreshed lockfile so dev-only puppeteer no longer pins the runtime ws at a vulnerable 8.17.0 (DoS/memory-disclosure advisories)
* GROK-18695: Docker: raised security floors (VEX) — claude-runtime: deb12 upgrade, npm@latest refresh, pip/setuptools bump, hono/@hono/node-server/ws floors, dropped unused workspace JDBC jars; mcp-server: express-rate-limit/fast-uri/path-to-regexp/qs/ip-address overrides
* GROK-20054: Report: Error: Claude runtime container is not running
* AI: Fixed query/script view going blank (tab unselected) on first click when switching back to it with the AI panel open — defer the panel dock/undock until after the view switch settles
* AI: Replaced the 15-min skill/agent sync poll with an on-demand, TTL-gated refresh of packages + shared connections — idle sessions no longer sync
* AI: Fixed shared-connection files that fail to download (e.g. invalid JSON) re-downloading on every sync
* AI: Voice input — while a prompt is being processed the loader shows a `Say "cancel" to stop` hint, and saying "stop"/"cancel" aborts the run instead of being sent as a new prompt
* AI: Fixed Enter key not submitting prompts in Chrome ≤ 50 / Dartium (no `KeyboardEvent.key`)
* AI: Prompts claimed by Datagrok's built-in handler now show a green "Handled natively" check instead of a Responses block
* AI: Ctrl+[ / Ctrl+] cycle through the current session's prompt history
* AI: Replaced the "Responses" accordion with a hover-only minimize icon that collapses a reply block to one line
* AI: Chat panel CSS now works in Chrome 50 — replaced flexbox `gap` with sibling margins, added `-webkit-` fallbacks for `filter` / `user-select` / `mask-image`
* AI: Unified the bottom controls row icons — same size, larger spacing, subtle hover background
* AI: Copy / thumbs-up / thumbs-down icons under a reply now appear only on hover of that message
* Added `src/polyfills.ts` (Chrome 50 / Dartium) — `crypto.randomUUID`, `Object.values`/`entries`/`fromEntries`, `String.prototype.trimStart`/`trimEnd`, `Array.prototype.flatMap`, `Element.prototype.append`/`prepend`/`replaceWith`; routed clipboard writes through a `copyToClipboard()` helper with an `execCommand` fallback
* AI: Added a Run button to the ribbon of file views opened from `MyFiles/agents/scripts/`
* AI: Added wand icon to open curated prompt suggestions menu (loaded from suggestions.yaml)
* AI: Assistant messages now show a code icon and a rerun icon for executed exec code
* GROK-20649: Scripts: Ribbon panel disappears when switching between tabs (Layout, Debug)

## 1.0.4 (2026-02-01)

* Grokky: Azure compatible client
* AI: Made a namespace, made a nested config, improved namings
* Got rid of "latest" versions
* Grokky: Refactor to Vercel AI

## 1.0.1 (2025-12-18)

* Grokky: Move stuff to proxy

## 1.0.0 (2025-12-17)

### Features

* Grokky: Invoking function and chains of functions
* Grokky: Fuzzy matching
* AI: Powersearch Search AI features
* Grokky: Add structured output and reuse Gemini session to avoid recreating on each call
* Grokky: AI sql

### Bug fixes

* GROK-19198: Duplicating AI icons issue