# Grokky

`Grokky` is a [package](https://datagrok.ai/help/develop/develop#packages) for the [Datagrok](https://datagrok.ai) platform

## Model credentials

Grokky's model is set in the package's credentials: **Browse > Platform > Plugins**, right-click **Grokky**,
**Credentials...**. **All users** is the default; a group on the left gives its members their own key and model.
Keep **Allow client side** off, so the values never reach the browser.

Every provider needs `apiKey` and `model` (the model every turn runs on, as the provider names it, e.g.
`claude-sonnet-5-5`). `provider` defaults to `Anthropic`.

| `provider`   | Also needs                                                                                  |
|--------------|---------------------------------------------------------------------------------------------|
| `Anthropic`  | — (optional `baseUrl`: a gateway in front of the Anthropic API)                             |
| `OpenAI`     | `baseUrl` only for a data-residency project (`https://<region>.api.openai.com`)             |
| `OpenRouter` | —                                                                                           |
| `Azure`      | `baseUrl`: the Azure resource, or a gateway in front of it (API Management)                 |
| `Bedrock`    | `region`: the AWS region the key was created in; or `baseUrl`: a VPC endpoint or a gateway in front of Bedrock |
| `Databricks` | `baseUrl`: the workspace; optional `service`: a model service (`<catalog>.<schema>.<name>`) to call `model` through |
| `Custom`     | `baseUrl`: the http or https endpoint; `apiFormat`: `anthropic-messages`, `openai-responses` or `openai-chat-completions` |

A gateway or proxy in front of the provider (API Management, Cloudflare AI Gateway, Portkey, LiteLLM, Kong, a VPC
endpoint) may need more. `Anthropic`, `Azure`, `Bedrock` and `Custom` take a gateway's `baseUrl`; the other three
credentials work with every provider:

| Credential      | Value                                                                                       |
|-----------------|---------------------------------------------------------------------------------------------|
| `baseUrl`       | The gateway's URL; it must serve the provider's own paths under it (`/v1/messages`, Azure's and Bedrock's `/anthropic/v1/messages`, ...). A query, such as `?api-version=2025-04-01-preview`, goes with every request |
| `header.<name>` | The header `<name>` on every model request, e.g. `header.cf-aig-authorization`, `header.x-portkey-provider`, `header.AI-Resource-Group` |
| `apiKeyHeader`  | The header that carries `apiKey` instead of `x-api-key` or `Authorization: Bearer`, e.g. `api-key`, `Ocp-Apim-Subscription-Key`, `x-litellm-api-key` |
| `baseModel`     | The model behind a gateway's alias or a deployment's own name, e.g. `claude-sonnet-5-5` for a `model` of `sonnet-prod` or of a Bedrock application inference profile ARN. Grokky picks the API format and the model's thinking and output limits by it; `model` still goes on the wire |

Not supported: keys that expire and must be refreshed (OAuth client credentials, Entra ID, Google Cloud tokens), the
server's own cloud identity (an IAM role, a managed identity), Vertex AI, client certificates, an outbound HTTP proxy,
and a gateway whose TLS certificate a public authority did not issue.

- A user without credentials gets an error in the AI panel.
- Header values, like the key, are hidden in the runtime's logs and errors.
- Changes reach a user on their next connection (a page reload).
- Do not set provider credentials on the `grokky-claude-runtime` container: the platform lays them over the package's.
- `POST /credentials/for/Grokky?group=<group>` saves with **Allow client side** on: turn it off in the dialog.

## External access

By default the assistant may search the web and read web pages: their queries and URLs go to the search vendors'
free tiers (Exa, Parallel, Firecrawl, Keenable), and its shell can reach any host the container can. To keep
organizational data inside the organization, restrict external access. The model endpoint stays the one exception.

| Setting | Where | Value |
|---|---|---|
| `externalAccess` | Grokky credentials, per group | `open` (default) or `restricted` |
| `allowedExternalTools` | Grokky credentials | Tools that may still run under `restricted`, e.g. `web_search` |
| `GROKKY_EXTERNAL_ACCESS` | `grokky-claude-runtime` container environment | `restricted`: every user, whatever the credentials say |
| `GROKKY_ALLOWED_EXTERNAL_TOOLS` | Container environment | The tools that may run under the container's restriction |
| `GROKKY_EGRESS_RESTRICTED` | Container environment | `true` once the network lets the container reach only the model endpoint and Datagrok |

Restricted, the assistant answers with Datagrok's own tools and its documentation. It refuses web search, web page
reading, any tool it does not know, and shell commands (`!cmd` included) unless `GROKKY_EGRESS_RESTRICTED` is `true`
or `allowedExternalTools` names `terminal`. Where both the credentials and the container restrict, a tool runs only
if both allow it. An invalid value fails the user's requests: the assistant never falls back to open access.

- For the guarantee to hold against everything the shell or a library could open, also limit the container's
  outbound network to the model endpoint, the Datagrok server and `github.com` (the documentation refresh), then
  set `GROKKY_EGRESS_RESTRICTED=true`. Allow `github.com` only while the terminal is off, or the shell can post to
  it.
- The assistant acts with the user's own Datagrok rights. What the user can send outside through Datagrok (a
  script with internet access, a connection to an external database, `grok.dapi.fetchProxy`, a request from the
  browser) the assistant can too: that is governed by the platform, not by this setting.
- Details: [External access](docs/CLAUDE_CODE_FLOW.md#external-access).
