import unittest

from grokky_agent import browser_tools, guard, session

RESTRICTED = guard.allowed_external_tools({'externalAccess': 'restricted', 'allowedExternalTools': 'web_search'})


class ExternalAccess(unittest.TestCase):
    def test_restricted_runs_only_internal_and_allowed_tools(self) -> None:
        for tool in ['read_file', 'datagrok_exec', 'mcp__datagrok__functions', 'listRows', 'web_search']:
            self.assertIsNone(guard.external_violation(tool, RESTRICTED, ['listRows']), tool)
        for tool in ['web_extract', 'terminal', 'x_search', 'mcp__other__op']:
            self.assertIsNotNone(guard.external_violation(tool, RESTRICTED, ['listRows']), tool)
        self.assertIsNone(guard.external_violation('terminal', guard.allowed_external_tools({}), []))

    def test_every_tool_of_a_session_is_classified(self) -> None:
        try:
            import toolsets
        except ImportError:
            self.skipTest('Hermes is not on the path')
        tools = {t for name in session.BASE_TOOLSETS if name != session.MCP_TOOLSET
                 for t in toolsets.resolve_toolset(name, include_registry=False)}
        tools |= {s['name'] for s in [browser_tools.EXEC, browser_tools.VERIFY, browser_tools.SHOW_ENTITIES,
                                      browser_tools.ASK_USER]}
        external = {'web_search', 'web_extract', 'terminal', 'process_manage'}
        self.assertEqual(tools - guard.INTERNAL_TOOLS - external, set())
