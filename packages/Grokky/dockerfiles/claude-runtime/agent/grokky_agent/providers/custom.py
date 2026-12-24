from ..formats import ApiMode
from .base import Credentials, Provider, ProviderError, Route

# What to check after a failed call, by its HTTP status; without one nothing answered as the API (a connection error,
# a login page instead of an event stream).
HINTS: dict[int | None, str] = {
    None: 'the baseUrl Grokky credential',
    401: 'the apiKey Grokky credential: a key the endpoint takes as a Bearer token, or in the apiKeyHeader header',
    404: 'the baseUrl, apiFormat and model Grokky credentials'}


class CustomProvider(Provider):
    """The customer's own gateway or self-hosted service at `baseUrl`, called in the `apiFormat` the admin names, with
    the key as a Bearer token."""

    name = 'Custom'
    key_kind = 'the key the endpoint takes as a Bearer token'
    model_example = 'claude-sonnet-5-5'

    def routes(self, credentials: Credentials) -> dict[ApiMode, Route]:
        mode = self.api_format(credentials, ('anthropic_messages', 'codex_responses', 'chat_completions'))
        url = self.base_url(credentials)
        if url is None:
            raise ProviderError("The baseUrl Grokky credential is not set: set the endpoint's http or https URL")
        route = Route(self.endpoint(url), bearer=True)
        self.refuse_subscription_token(credentials.get('apiKey') or '', route.url)
        return {mode: route}

    def error_hint(self, status: int | None) -> str:
        return f' (check {HINTS[status]})' if status in HINTS else ''
