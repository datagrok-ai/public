// Custom viewer initialization function. In a package, declare it with the viewer as its first input (//input: viewer v) to run it for every user.
// Нou can attach bevahior to functions that could be saved in the layout, etc.
// For JS-based initialization, see init-script.js


// This function is dynamically registered for the sake of simplicity, so it runs only for users who
// turned on Settings > Beta > Allow event scripts.
grok.functions.register({
  signature: 'void initScatterSquare(viewer v)',
  run: (v) => {
    v.onAfterDrawScene.subscribe((_) => {
      v.canvas.getContext('2d')
        .setFillStyle('red')
        .fillRect(100, 100, 50, 50);
    });
  }
});

grok.shell
  .addTableView(grok.data.demo.demog())
  .scatterPlot({initializationFunction: 'initScatterSquare'});