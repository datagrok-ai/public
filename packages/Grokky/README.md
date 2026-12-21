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

Set the `externalAccess` credential to `restricted` to keep the assistant from sending data outside the organization;
`GROKKY_EXTERNAL_ACCESS=restricted` on the `grokky-claude-runtime` container does it for every user. The model
endpoint and Datagrok's own tools and documentation keep working. Web search, web page reading, shell commands and
any tool Grokky does not know are refused, except those `allowedExternalTools` names (e.g. `web_search, terminal`).

- Shell commands can reach any host: name `terminal` only when the container's network reaches nothing but the
  model endpoint, Datagrok and `github.com` (the documentation refresh).
- The assistant acts with the user's own Datagrok rights: what the user can send out through Datagrok (scripts,
  external connections, `fetchProxy`, the browser) is governed by the platform, not by this setting.
