import json
from pathlib import Path
from typing import Any

from ruamel.yaml import YAML

from . import guard
from .protocol import Settings

HERE = Path(__file__).parent


def load_yaml(name: str) -> Any:
    return YAML(typ='safe').load(HERE / name)


def write_home(home: Path, settings: Settings, alias: str | None) -> None:
    """Writes Hermes' config. `alias` is the model's name on the wire where Hermes knows it by another (baseModel):
    Hermes' summary call for compression skips the llm_request middleware that puts the alias on every other call."""
    config = load_yaml('hermes.yaml')
    config['skills']['external_dirs'] = [settings['skillsDir']]
    config['compression']['threshold_tokens'] = settings['compressionThresholdTokens']
    if alias:
        config['auxiliary']['compression'] = {'model': alias}
    if 'web' in guard.restricted_toolsets(settings['externalAccess']):
        # A web call that got past the policy then finds no search vendor to send it to.
        config['web'] = {'keyless_fallback': False}
    # As JSON, which is YAML, a string such as "off" reaches Hermes as a string whatever YAML version it reads.
    (home / 'config.yaml').write_text(json.dumps(config))
    plugins = home / 'plugins'
    plugins.mkdir(mode=0o700, parents=True, exist_ok=True)
    link = plugins / 'grokky'
    link.unlink(missing_ok=True)
    link.symlink_to(HERE / 'hermes_plugin')
