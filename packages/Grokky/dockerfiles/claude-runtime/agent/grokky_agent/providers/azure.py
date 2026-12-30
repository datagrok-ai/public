import re
from urllib.parse import urlsplit

from ..formats import ApiMode
from .base import CLAUDE, Credentials, Provider, ProviderError, Route

# A Microsoft Foundry resource serves Claude and GPT, an Azure OpenAI resource GPT only. Claude speaks the Messages API
# under /anthropic, GPT the v1 API under /openai/v1, which takes no api-version:
# https://learn.microsoft.com/en-us/azure/foundry/foundry-models/how-to/use-foundry-models-claude
# https://learn.microsoft.com/en-us/azure/foundry/openai/api-version-lifecycle
RESOURCE = re.compile(r'https://[a-z0-9](?:[a-z0-9-]*[a-z0-9])?\.(services\.ai|openai)\.azure\.com')
# Azure answers an unknown deployment with 404.
HINTS: dict[int | None, str] = {
    401: ' (check the apiKey Grokky credential: a key of the Azure resource or gateway in baseUrl)',
    404: ' (check that baseUrl is the Azure resource or a gateway serving its paths, and that model names one of '
         'its deployments)'}


class AzureProvider(Provider):
    """Claude on Microsoft Foundry and GPT on Azure OpenAI, called by deployment name with the resource's key, at the
    resource or at a gateway in front of it (API Management) that serves the resource's paths."""

    name = 'Azure'
    key_kind = 'a key of the Azure resource'
    model_example = 'claude-sonnet-5-5 (a deployment name)'

    def routes(self, credentials: Credentials) -> dict[ApiMode, Route]:
        url = self.base_url(credentials) or ''
        resource = RESOURCE.fullmatch(url.lower())
        if not url or (not resource and (urlsplit(url).hostname or '').endswith('.azure.com')):
            raise ProviderError('The baseUrl Grokky credential must be the Azure resource: '
                                'https://<resource>.services.ai.azure.com, or https://<resource>.openai.azure.com '
                                'for GPT only; or the URL of a gateway in front of it')
        gpt_only = resource is not None and resource[1] == 'openai'
        if CLAUDE.search(self.base_model):
            if gpt_only:
                raise ProviderError('The model Grokky credential names a Claude deployment, which needs a '
                                    'Microsoft Foundry resource, https://<resource>.services.ai.azure.com: an Azure '
                                    'OpenAI resource serves GPT only')
            # Hermes picks a Claude request's thinking and sampling settings by the model name, and turns the dots
            # of a claude-* name into hyphens.
            if '.' in self.base_model:
                raise ProviderError('The model Grokky credential names a Claude deployment with a dot in its '
                                    'name: name the deployment after its model id, as Azure does by default, or '
                                    'set baseModel to that id')
        routes: dict[ApiMode, Route] = {'codex_responses': Route(self.endpoint(url + '/openai/v1'))}
        if not gpt_only:
            routes['anthropic_messages'] = Route(self.endpoint(url + '/anthropic'))
        return routes

    def error_hint(self, status: int | None) -> str:
        return HINTS.get(status, '')
