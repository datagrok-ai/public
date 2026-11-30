// Access requests: the requests waiting for you to resolve, and asking for a permission you lack.

(async () => {
  // Requests for permissions you can grant, and for memberships in the groups you administer
  const pending = await grok.dapi.permissions.listRequests();
  grok.shell.info(`To resolve: ${pending.permissionRequests.length} permission and ` +
    `${pending.membershipRequests.length} membership requests`);
  for (const r of pending.permissionRequests)
    console.log(`${r.id}: ${r.permission ?? r.message} on ${r.entityName ?? r.entityId ?? 'the platform'}`);

  // Resolving a permission request:
  //   await grok.dapi.permissions.approveRequest(id);                                   // grants what was asked
  //   await grok.dapi.permissions.approveRequest(id, {permissions: ['View', 'Edit']});  // grants more
  //   await grok.dapi.permissions.approveRequest(id, {addToGroupId: group.id});         // adds to a group that has it
  //   await grok.dapi.permissions.denyRequest(id);

  // Asking for a global permission; those who can grant it are notified.
  // For a permission on an entity: grok.dapi.permissions.requestAccess(entity, 'Edit', 'a note for the approver')
  const permission = DG.Permission.CREATE_DOMAIN_SCHEMA;
  if (await grok.dapi.permissions.checkGlobal(permission))
    grok.shell.info(`You already have ${permission}`);
  else {
    const request = await grok.dapi.permissions.requestAccess(null, permission, 'To try the Domains samples');
    grok.shell.info(`Requested ${request.permission}`);
  }
})();
