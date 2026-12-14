/** The space a saved entity lives in, read from its namespace: a move into a space renames the entity
 *  `<space nqName>:<name>` (`Root:Sub:Flow`). Null for the user's own namespace, a package's, or a space the
 *  user can't see. */

import * as grok from 'datagrok-api/grok';
import * as DG from 'datagrok-api/dg';

export async function spaceOf(entity: DG.Entity): Promise<DG.Project | null> {
  const nq = entity.nqName ?? '';
  const cut = nq.lastIndexOf(':');
  if (cut <= 0) return null;
  const parts = nq.slice(0, cut).split(':');
  const roots = await grok.dapi.spaces.list();
  let space = roots.find((p) => p.nqName === parts[0]) ?? null;
  for (let i = 1; space != null && i < parts.length; i++) {
    const nqName = parts.slice(0, i + 1).join(':');
    const client = grok.dapi.spaces.id(space.id).children as DG.SpaceChildrenClient & {
      ofTypes?: (types: string, includeLinked: boolean) => DG.SpaceChildrenClient};
    // `filter(types)` is deprecated for `ofTypes`, which older platforms lack
    const subspaces = client.ofTypes ? client.ofTypes('Project', false) : client.filter('Project', false);
    const children: DG.Entity[] = await subspaces.list();
    space = (children.find((c) => c instanceof DG.Project && c.nqName === nqName) as DG.Project | undefined) ?? null;
  }
  return space;
}
