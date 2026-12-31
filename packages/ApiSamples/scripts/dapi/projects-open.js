// find a dashboard, open it and close everything else
const project = await grok.dapi.projects
  .filter('isDashboard = true and isEntity = false and isPackage = false and isRoot = false')
  .first();
if (project) {
  await project.open({closeAll: true});

  // a shortcut method: finds the project by the name shown in the UI and opens it
  await grok.dapi.projects.open(project.friendlyName, {closeAll: true});
}
