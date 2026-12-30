import re

from ..formats import ApiMode
from ..hermes import Connection
from .base import CLAUDE, Credentials, Provider, ProviderError, Route

# The AWS commercial regions: GovCloud has no global inference profiles, and China has a domain of its own.
REGION = re.compile(r'(af|ap|ca|eu|il|me|mx|sa|us)-[a-z]+-\d{1,2}')


class BedrockProvider(Provider):
    """Models on Amazon Bedrock's bedrock-runtime endpoint with an Amazon Bedrock API key: Claude on the Messages API
    (the key as x-api-key), GPT on the Responses API (as Bearer), and every other model (Qwen, Kimi, ...) on the
    Converse API. A model is named by its inference profile,
    such as global.anthropic.claude-sonnet-5-5: a global profile reaches the model from every commercial region at the
    vendor's own price, a geographic one costs 10% more
    (https://docs.aws.amazon.com/bedrock/latest/userguide/models-endpoint-availability.html).
    `baseUrl` replaces the region's endpoint: a VPC endpoint's own name, or a gateway serving Bedrock's paths.
    `apiFormat` overrides the choice by the model's name."""

    name = 'Bedrock'
    key_kind = 'an Amazon Bedrock API key'
    model_example = 'global.anthropic.claude-sonnet-5-5'

    def routes(self, credentials: Credentials) -> dict[ApiMode, Route]:
        host = self.base_url(credentials)
        self.gateway = host is not None
        self.region = credentials.get('region') or ('us-east-1' if host else '')
        if not REGION.fullmatch(self.region):
            raise ProviderError('The region Grokky credential must name the AWS commercial region the Bedrock API '
                                'key was created in, such as us-east-1')
        host = host or f'https://bedrock-runtime.{self.region}.amazonaws.com'
        routes: dict[ApiMode, Route] = {'anthropic_messages': Route(self.endpoint(host + '/anthropic')),
                                        'codex_responses': Route(self.endpoint(host + '/openai/v1')),
                                        'bedrock_converse': Route(self.endpoint(host))}
        self.api_mode = self.api_format(credentials, routes) if credentials.get('apiFormat') else None
        return routes

    def mode(self) -> ApiMode:
        if self.api_mode:
            return self.api_mode
        if CLAUDE.search(self.base_model):
            return 'anthropic_messages'
        return 'codex_responses' if re.match(r'([a-z]+\.)?openai\.', self.base_model) else 'bedrock_converse'

    def connection(self) -> Connection:
        if self.format.mode != 'bedrock_converse':
            return super().connection()
        # Hermes' own Bedrock provider; hermes.use_bedrock_key gives its boto3 clients the key and the endpoint. Hermes
        # takes only the region from base_url, and its calls recurse without end on any other host (a VPC endpoint,
        # a gateway), so it gets the region's own.
        return {'provider': 'bedrock', 'api_mode': 'bedrock_converse',
                'base_url': f'https://bedrock-runtime.{self.region}.amazonaws.com', 'api_key': 'aws-sdk'}

    def error_hint(self, status: int | None) -> str:
        if status not in (401, 403):
            return ''
        if self.gateway:
            return (' (check the apiKey Grokky credential: an Amazon Bedrock API key, or the key of the gateway at '
                    'baseUrl)')
        return (' (check the apiKey and region Grokky credentials: a Bedrock API key works only in the region it '
                'was created in, and only for the models its IAM user may invoke)')
