import re
from abc import ABC, abstractmethod
from collections.abc import Iterable
from typing import ClassVar, NamedTuple
from urllib.parse import parse_qsl, urlsplit, urlunsplit

from .. import hermes
from ..formats import FORMATS, ApiFormat, ApiMode
from ..hermes import Connection, Usage
from ..protocol import JsonObject

Credentials = dict[str, str]

# Claude speaks Anthropic's Messages API everywhere; GPT calls tools reliably only through OpenAI's Responses API.
CLAUDE = re.compile(r'claude', re.IGNORECASE)
LOCAL_HOST = r'(127\.0\.0\.1|localhost|\[::1\]|host\.docker\.internal)'
# Hermes sends any other sk-ant-* key, a JWT or a cc- token to api.anthropic.com as a Claude subscription login under
# Claude Code's identity (agent/anthropic_credentials.py _is_oauth_token), which Anthropic allows only in its own apps.
SUBSCRIPTION_TOKEN = re.compile(r'^(sk-ant-(?!api|usr|svc|admin)|eyJ|cc-)')
# The model clients append their route to the path and cannot carry user info or a fragment; a query goes out on
# every request (hermes.add_to_requests). A host with a trailing dot or outside ASCII is refused: Hermes drops the dot,
# and IDNA may map a fullwidth letter onto its ASCII one, either of which can turn another host into
# api.anthropic.com. Plain http is allowed for a self-hosted service without TLS; the key and the conversations then
# travel unencrypted.
BASE_URL = re.compile(r'https?://[\w-]+(\.[\w-]+)*(:\d+)?(/[^?#\s]*)?(\?[^#\s]*)?', re.ASCII)
# A `header.<name>` credential sends the header <name> with every model request.
HEADER = 'header.'
HEADER_NAME = re.compile(r"[!#$%&'*+.^_`|~0-9A-Za-z-]+")
HEADER_VALUE = re.compile(r'[\x20-\x7e]*')


class ProviderError(ValueError):
    """The Grokky credentials cannot be used with this provider."""


class Route(NamedTuple):
    """Where a provider serves a wire format, and whether the key goes out as a Bearer token. On the Anthropic
    Messages format Hermes sends a string key as x-api-key and a callable's as Bearer (hermes.send_keys_by_type);
    the OpenAI formats always send Bearer."""
    url: str
    bearer: bool = False


class Provider(ABC):
    """A model API the agent runs on: the Grokky credentials it takes, the wire formats it serves and where, and
    the one model every turn runs on, named by the `model` credential as the provider names it. A gateway's alias or
    a deployment's own name says nothing of the model behind it, by which Hermes sets thinking and output limits and
    a provider picks the format: `baseModel` names that model, and `model` still goes out on the wire."""

    name: ClassVar[str]
    # What the apiKey credential must be, for the message when it is missing.
    key_kind: ClassVar[str]
    # A model as this provider names it, for the message when the model credential is missing.
    model_example: ClassVar[str]
    # The price list Hermes keeps for this provider (agent/usage_pricing.py). Without one, or for a model the list
    # lacks, a turn's cost is unknown and only its call limit bounds it.
    billing: ClassVar[str | None] = None

    def __init__(self, credentials: Credentials) -> None:
        self.test_upstream = credentials.get('TEST_UPSTREAM')
        self.model = self._model(credentials)
        self.base_model = (credentials.get('baseModel') or '').strip() or self.model
        # The baseUrl credential's query, sent with every request.
        self.query: dict[str, str] = {}
        routes = self.routes(credentials)
        mode = next(iter(routes)) if len(routes) == 1 else self.mode()
        self.format: ApiFormat = FORMATS[mode]
        self.route = routes[mode]
        key = credentials.get('apiKey')
        if not key:
            raise ProviderError(f'The apiKey Grokky credential is not set: set {self.key_kind}')
        if re.search(r'[^\x21-\x7e]', key):
            raise ProviderError('The apiKey Grokky credential contains whitespace or control characters')
        self.check_key(key)
        self.key = key
        self.key_header = (credentials.get('apiKeyHeader') or '').strip() or None
        if self.key_header and not HEADER_NAME.fullmatch(self.key_header):
            raise ProviderError('The apiKeyHeader Grokky credential is not an HTTP header name')
        self.headers: dict[str, str] = {}
        for name, value in credentials.items():
            if not name.startswith(HEADER):
                continue
            if not HEADER_NAME.fullmatch(name[len(HEADER):]):
                raise ProviderError(f'The {name} Grokky credential does not name an HTTP header')
            if not HEADER_VALUE.fullmatch(value):
                raise ProviderError(f'The {name} Grokky credential contains characters a header cannot carry')
            self.headers[name[len(HEADER):]] = value

    def api_format(self, credentials: Credentials, modes: Iterable[ApiMode]) -> ApiMode:
        """The format the apiFormat credential names, one of `modes`."""
        names = {FORMATS[mode].credential: mode for mode in modes}
        name = credentials.get('apiFormat') or ''
        if name not in names:
            raise ProviderError(f'The apiFormat Grokky credential must be one of {", ".join(names)}')
        return names[name]

    def mode(self) -> ApiMode:
        """The format of the model on a provider that serves several."""
        return 'anthropic_messages' if CLAUDE.search(self.base_model) else 'codex_responses'

    @abstractmethod
    def routes(self, credentials: Credentials) -> dict[ApiMode, Route]:
        """The wire formats this provider serves, each with where; with two, a Claude model is called in Anthropic's
        Messages format and any other in OpenAI's Responses one."""

    def check_key(self, key: str) -> None:
        """Refuses a key of the wrong kind before a call is made."""
        return None

    def connection(self) -> Connection:
        """How Hermes reaches the model: always an explicit Hermes provider id, never `auto` or empty, with which
        Hermes would pick a provider and a credential itself."""
        key = self.key
        bearer = self.route.bearer and self.format.mode == 'anthropic_messages'
        return {'provider': 'custom', 'api_mode': self.format.mode, 'base_url': self.route.url,
                'api_key': (lambda: key) if bearer else key}

    def patch_request(self, api_mode: str, request: JsonObject, system_prompt: str,
                      output_schema: JsonObject | None) -> JsonObject:
        """The outgoing request with the turn's system prompt, if any, and output format."""
        out = FORMATS[api_mode].patch(request, system_prompt, output_schema)
        # Hermes renames Claude on the Messages format (anthropic/claude-sonnet-5.5 → claude-sonnet-5-5) and knows
        # only the base model; the provider routes by its own name.
        if api_mode == 'anthropic_messages' or self.base_model != self.model:
            out['modelId' if api_mode == 'bedrock_converse' else 'model'] = self.model
        return out

    def cost(self, usage: Usage) -> float | None:
        """USD for one call, or None when Hermes has no price for the model."""
        return hermes.usage_cost(self.base_model, usage, self.billing, self.route.url) if self.billing else None

    def error_hint(self, status: int | None) -> str:
        """Added to a failed call's message, e.g. what to check for a rejected key."""
        return ''

    def base_url(self, credentials: Credentials) -> str | None:
        """The baseUrl credential without its query, which goes to `query`, and without a trailing slash; None when
        it is not set."""
        url = (credentials.get('baseUrl') or '').strip()
        if not url:
            return None
        if not BASE_URL.fullmatch(url):
            raise ProviderError('The baseUrl Grokky credential must be an http or https URL, without user info or a '
                                'fragment')
        parts = urlsplit(url)
        self.query = dict(parse_qsl(parts.query, keep_blank_values=True))
        return urlunsplit(parts._replace(query='')).rstrip('/')

    def endpoint(self, url: str) -> str:
        """The URL, or with TEST_UPSTREAM set, the URL with its scheme, host and port replaced: the path stays, so a
        test stub sees each route's real path. The override may name only a local host, or this URL's own host over
        https for a stub answering under that name."""
        if not self.test_upstream:
            return url
        real = urlsplit(url)
        if not re.fullmatch(rf'(https?://{LOCAL_HOST}|https://{re.escape(real.hostname or "")})(:\d+)?/?',
                            self.test_upstream):
            raise ProviderError("TEST_UPSTREAM may only name a local test host, or the provider's own host over https")
        upstream = urlsplit(self.test_upstream)
        return urlunsplit(real._replace(scheme=upstream.scheme, netloc=upstream.netloc))

    @staticmethod
    def refuse_subscription_token(key: str, url: str) -> None:
        """Refuses a Claude subscription token bound for api.anthropic.com; other hosts take JWTs (Entra ID, OAuth)."""
        if urlsplit(url).hostname == 'api.anthropic.com' and SUBSCRIPTION_TOKEN.match(key.strip()):
            raise ProviderError('The apiKey Grokky credential is a Claude subscription token: '
                                'set an Anthropic Console API key')

    def _model(self, credentials: Credentials) -> str:
        model = (credentials.get('model') or '').strip()
        if not model:
            raise ProviderError(f'The model Grokky credential is not set: name the model as {self.name} names '
                                f'it, such as {self.model_example}')
        if re.search(r'\s', model):
            raise ProviderError('The model Grokky credential contains whitespace')
        return model
