import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';

import '../css/chembl.css';

export const DEMO_SERVER = 'db.datagrok.ai';
export const OWN = 'Own';

type Database = {key: string, caption: string, connections: string[], demoPort: number, demoDb: string};
type Settings = {[name: string]: any};

/** The databases the package queries; `<key>Source`, `<key>Server` and `<key>Db` are its settings. */
export const DATABASES: Database[] = [
  {key: 'chembl', caption: 'ChEMBL', connections: ['Chembl', 'ChemblSql'], demoPort: 54325, demoDb: 'chembl'},
  {key: 'unichem', caption: 'UniChem', connections: ['Unichem'], demoPort: 54326, demoDb: 'unichem'},
];

function packageConnections(): Promise<DG.DataConnection[]> {
  return grok.dapi.connections.filter('namespace = "Chembl:"').list();
}

/** The connections of a database. A platform without the fix of core#1923 renames a saved `Chembl` to `Chembl_1`
 * (the package's container is its namesake), so a numeric suffix is ignored. */
function connectionsOf(d: Database, connections: DG.DataConnection[]): DG.DataConnection[] {
  return connections.filter((c) => d.connections.includes(c.name.replace(/_\d+$/, '')));
}

/** Where the settings point a database; null when it is an own one with no server given. */
export function target(d: Database, settings: Settings): {server: string, port: number | null, db: string} | null {
  if (settings[`${d.key}Source`] === DEMO_SERVER)
    return {server: DEMO_SERVER, port: d.demoPort, db: d.demoDb};
  const server = `${settings[`${d.key}Server`] ?? ''}`.trim();
  if (!server)
    return null;
  const hostPort = /^(.+):(\d+)$/.exec(server);
  return {server: hostPort ? hostPort[1] : server, port: hostPort ? +hostPort[2] : null,
    db: `${settings[`${d.key}Db`] ?? ''}`.trim()};
}

/** Points the package's deployed connections at the databases the settings name: a package publish writes them
 * anew from `connections/*.json`. Credentials are left as they are. Answers the connections changed, and those the
 * platform renamed on the way. */
export async function applyDatabaseSettings(settings: Settings, onlyIfPermitted = false):
  Promise<{changed: string[], renamed: string[]}> {
  const connections = await packageConnections();
  const changed: string[] = [];
  const renamed: string[] = [];
  for (const d of DATABASES) {
    const t = target(d, settings);
    for (const conn of t ? connectionsOf(d, connections) : []) {
      const p = conn.parameters;
      if (p.server === t!.server && (p.port ?? null) === t!.port && p.db === t!.db)
        continue;
      if (onlyIfPermitted && !(await grok.dapi.permissions.check(conn, 'Edit')))
        continue;
      p.server = t!.server;
      p.db = t!.db;
      if (t!.port === null)
        p.delete('port');
      else
        p.port = t!.port;
      const name = conn.name;
      const saved = await grok.dapi.connections.save(conn, {saveCredentials: false});
      changed.push(conn.friendlyName);
      if (saved.name !== name)
        renamed.push(`${name} to ${saved.name}`);
    }
  }
  return {changed, renamed};
}

export const RENAMED = 'This platform version renames a saved package connection (core#1923), and what finds it ' +
  'by name (the ChEMBL identifier explorer, enrichments) stops working until the package is published again: ';

export function settingsEditor(props: DG.Property[]): DG.Widget {
  const prop = (name: string) => props.find((p) => p.name === name)!;
  const values: Settings = {};
  const set = (name: string, value: any) => prop(name).set(null, values[name] = value);
  for (const p of props)
    set(p.name, p.get(null) ?? p.defaultValue);

  const connections = packageConnections();
  const root = ui.divV([], 'chembl-settings');
  for (const d of DATABASES) {
    const server = ui.input.string('Server', {value: values[`${d.key}Server`], nullable: true,
      tooltipText: 'Host, or host:port',
      onValueChanged: (v) => set(`${d.key}Server`, v ?? '')});
    const db = ui.input.string('Database', {value: values[`${d.key}Db`], nullable: true,
      onValueChanged: (v) => set(`${d.key}Db`, v ?? '')});
    const warning = ui.divText(`${d.caption} queries, with the structures and identifiers you search for, are sent ` +
      `to ${DEMO_SERVER}: this data leaves your Datagrok instance.`, 'chembl-settings-warning');
    const links = ui.divH([ui.divText('Edit connection:')], 'chembl-settings-links');
    connections.then((list) => {
      for (const conn of connectionsOf(d, list))
        links.append(ui.render(conn));
    });
    const update = () => {
      const own = values[`${d.key}Source`] !== DEMO_SERVER;
      for (const e of [server.root, db.root, links])
        e.style.display = own ? '' : 'none';
      warning.style.display = own ? 'none' : '';
    };
    const source = ui.input.choice(d.caption, {value: values[`${d.key}Source`], items: [OWN, DEMO_SERVER],
      nullable: false, tooltipText: `The ${d.caption} database the package's queries run against`,
      onValueChanged: (v) => {
        set(`${d.key}Source`, v);
        update();
      }});
    update();
    root.append(ui.form([source, server, db]), warning, links);
  }

  // The platform saves the properties with its own SAVE button and tells the editor nothing.
  ui.tools.waitForElementInDom(root).then(() => {
    let host = root.parentElement;
    while (host && !host.querySelector('.grok-package-settings-save'))
      host = host.parentElement;
    host?.querySelector('.grok-package-settings-save')!.addEventListener('click', async () => {
      try {
        const {changed, renamed} = await applyDatabaseSettings(values);
        if (changed.length > 0)
          grok.shell.info(`Updated connections: ${changed.join(', ')}`);
        if (renamed.length > 0)
          grok.shell.warning(RENAMED + renamed.join(', '));
      } catch (e: any) {
        grok.shell.error(`Could not update the ChEMBL connections: ${e?.message ?? e}`);
      }
    });
  });
  return DG.Widget.fromRoot(root);
}
