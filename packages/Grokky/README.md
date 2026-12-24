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
| `Bedrock`    | `region`: the AWS region the key was created in; or `baseUrl`: a VPC endpoint or a gateway in front of Bedrock; optional `apiFormat`: `anthropic-messages`, `openai-responses` or `bedrock-converse` |
| `Databricks` | `baseUrl`: the workspace; optional `service`: a model service (`<catalog>.<schema>.<name>`) to call `model` through |
| `Custom`     | `baseUrl`: the http or https endpoint; `apiFormat`: `anthropic-messages`, `openai-responses` or `openai-chat-completions` |

A gateway or proxy in front of the provider (API Management, Cloudflare AI Gateway, Portkey, LiteLLM, Kong, a VPC
endpoint) may need more. `Anthropic`, `Azure`, `Bedrock` and `Custom` take a gateway's `baseUrl`; the other three
credentials work with every provider:

| Credential      | Value                                                                                       |
|-----------------|---------------------------------------------------------------------------------------------|
| `baseUrl`       | The gateway's URL; it must serve the provider's own paths under it (`/v1/messages`, Azure's and Bedrock's `/anthropic/v1/messages`, ...). For a Bedrock gateway that serves Claude only on the Converse API (`/model/<model>/converse-stream`), set `apiFormat` to `bedrock-converse`. A query, such as `?api-version=2025-04-01-preview`, goes with every request |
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

**Restrict external access** in the plugin's settings turns off web search and web page reading, so the assistant
sends data only to its model and Datagrok. Its shell and the code it runs in the browser stay on: for a hard
guarantee, also limit the `grokky-claude-runtime` container's outbound network to the model endpoint, Datagrok and
`github.com` (the documentation refresh).
