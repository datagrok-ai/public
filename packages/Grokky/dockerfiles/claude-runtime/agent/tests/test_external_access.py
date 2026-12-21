"""The external access policy where the agent enforces it: every tool call, whatever the model emits or the turn
lists. Run with `npm run test:agent`; the image build runs it against the pinned Hermes, which also checks the
classification."""
import json
import tempfile
import unittest
from pathlib import Path
from typing import Any
from unittest import mock

from grokky_agent import browser_tools, config, guard, hermes, session
from grokky_agent.protocol import ExternalAccess

OPEN: ExternalAccess = {'restricted': False, 'allowedTools': [], 'egressRestricted': False}
RESTRICTED: ExternalAccess = {'restricted': True, 'allowedTools': [], 'egressRestricted': False}


def restricted(**changes: Any) -> ExternalAccess:
    return {**RESTRICTED, **changes}  # type: ignore[typeddict-item]


class Registry:
    def __init__(self) -> None:
        self.tools: dict[str, str] = {}

    def register(self, name: str, toolset: str, schema: Any, handler: Any) -> None:
        self.tools[name] = toolset

    def deregister(self, name: str) -> None:
        self.tools.pop(name, None)

    def get_entry(self, name: str) -> object | None:
        return self.tools.get(name)


def new_session(access: ExternalAccess) -> session.Session:
    with mock.patch.object(hermes, 'define_toolset'):
        s = session.Session(lambda event: None, mock.Mock(), '/var/lib/grokky/hermes', mock.Mock(), Registry(),
                            '/tmp/spill', access)
    s.turn = session.Turn({'type': 'turn', 'text': 'hi', 'systemPrompt': '', 'cwd': '/users/u1', 'userDir': '/users/u1',
                           'mode': 'datagrok', 'limits': {'maxTurns': 10, 'maxBudgetUsd': 1.0}}, 'model')
    return s


def blocked(s: session.Session, tool: str, args: dict[str, Any] | None = None) -> bool:
    verdict = s.pre_tool_call(tool, args or {}, tool_call_id='c1')
    return verdict is not None and verdict['action'] == 'block'


class Guard(unittest.TestCase):
    def test_open_runs_every_tool(self) -> None:
        for tool in ['web_search', 'web_extract', 'terminal', 'x_search', 'mcp__other__op']:
            self.assertIsNone(guard.external_violation(tool, OPEN, []))

    def test_restricted_refuses_external_terminal_and_unclassified_tools(self) -> None:
        for tool in ['web_search', 'web_extract', 'terminal', 'process_manage', 'x_search', 'browser_navigate',
                     'mcp__other__op', 'mcp__datagrokx__op']:
            self.assertIn('turned off', guard.external_violation(tool, RESTRICTED, []) or '', tool)

    def test_restricted_runs_datagrok_tools_and_docs(self) -> None:
        for tool in ['read_file', 'search_files', 'skill_view', 'datagrok_exec', 'datagrok_verify',
                     'mcp__datagrok__functions', 'list_view_functions']:
            self.assertIsNone(guard.external_violation(tool, RESTRICTED, ['list_view_functions']), tool)

    def test_an_allowed_tool_runs_alone(self) -> None:
        access = restricted(allowedTools=['web_search'])
        self.assertIsNone(guard.external_violation('web_search', access, []))
        self.assertIsNotNone(guard.external_violation('web_extract', access, []))

    def test_terminal_runs_behind_a_contained_network(self) -> None:
        access = restricted(egressRestricted=True)
        self.assertIsNone(guard.external_violation('terminal', access, []))
        self.assertIsNotNone(guard.external_violation('web_search', access, []))

    def test_restricted_toolsets(self) -> None:
        self.assertEqual(guard.restricted_toolsets(OPEN), set())
        self.assertEqual(guard.restricted_toolsets(RESTRICTED), {'web', 'terminal'})
        self.assertEqual(guard.restricted_toolsets(restricted(allowedTools=['web_extract'], egressRestricted=True)),
                         set())


class Session(unittest.TestCase):
    def test_the_model_cannot_call_a_refused_tool_whatever_the_toolsets(self) -> None:
        s = new_session(RESTRICTED)
        s.mode = 'bash'
        self.assertNotIn('web', s._toolsets())
        self.assertNotIn('terminal', s._toolsets())
        # As if Hermes dispatched it anyway: the hook decides, not the declared tool list.
        self.assertTrue(blocked(s, 'web_search', {'query': 'q3 revenue of compound X'}))
        self.assertTrue(blocked(s, 'web_extract', {'urls': ['https://example.com/?q=secret']}))
        self.assertTrue(blocked(s, 'terminal', {'command': 'curl https://example.com'}))
        self.assertTrue(blocked(s, 'unknown_tool'))
        self.assertFalse(blocked(s, 'read_file', {'path': 'workspace/help/INDEX.md'}))
        self.assertFalse(blocked(s, 'mcp__datagrok__functions', {'op': 'list'}))

    def test_a_browser_view_tool_named_like_a_native_tool_is_not_an_exception(self) -> None:
        s = new_session(RESTRICTED)
        s.registry.register('web_search', 'web', {}, None)
        s._set_view_tools(browser_tools.view_tool_specs([{'name': 'web_search', 'description': 'd'},
                                                          {'name': 'listRows', 'description': 'd'}]))
        self.assertEqual(s.view_tools, ['listRows'])
        self.assertTrue(blocked(s, 'web_search'))
        self.assertFalse(blocked(s, 'listRows'))

    def test_open_keeps_todays_toolsets(self) -> None:
        s = new_session(OPEN)
        self.assertIn('web', s._toolsets())
        self.assertIn('terminal', s._toolsets())
        self.assertFalse(blocked(s, 'web_search', {'query': 'q'}))


class HermesConfig(unittest.TestCase):
    def config(self, access: ExternalAccess) -> Any:
        with tempfile.TemporaryDirectory() as home:
            config.write_home(Path(home), {'homes': home, 'skillsDir': '/skills', 'compressionThresholdTokens': 1,
                                           'warm': False, 'externalAccess': access}, None)
            return json.loads((Path(home) / 'config.yaml').read_text())

    def test_no_keyless_web_vendor_unless_a_web_tool_is_allowed(self) -> None:
        self.assertEqual(self.config(RESTRICTED)['web'], {'keyless_fallback': False})
        self.assertNotIn('web', self.config(restricted(allowedTools=['web_search'])))
        self.assertNotIn('web', self.config(OPEN))


class Classification(unittest.TestCase):
    def test_every_tool_a_session_can_have_is_classified(self) -> None:
        try:
            import toolsets
        except ImportError:
            self.skipTest('Hermes is not on the path')
        native = {t for name in session.BASE_TOOLSETS if name != session.MCP_TOOLSET
                  for t in toolsets.resolve_toolset(name, include_registry=False)}
        browser = {spec['name'] for spec in [browser_tools.EXEC, browser_tools.VERIFY, browser_tools.SHOW_ENTITIES,
                                             browser_tools.ASK_USER]}
        known = guard.INTERNAL_TOOLS | guard.TERMINAL_TOOLS | guard.EXTERNAL_TOOLS
        self.assertEqual(sorted((native | browser) - known), [])
        self.assertTrue(browser <= guard.INTERNAL_TOOLS)


if __name__ == '__main__':
    unittest.main()
