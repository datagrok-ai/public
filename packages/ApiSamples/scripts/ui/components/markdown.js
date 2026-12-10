// Render markdown 

let document = `# Intro
Datagrok unlocks the value of the complex data by empowering non-technical users to: \n 
  * [Discover](/help/discover/fair). 
  * [Cleanse](/help/transform/data-wrangling). 
  * [Visualize](/help/visualize/viewers).
  * [Explore data](/help/#explore).
  * [Build and deploy predictive models](/help/learn/predictive-modeling).
  * [Collaborate with others](/help/collaborate/sharing).
`;

// Markdown is sanitized: scripts, event handlers and inline styles are dropped
let untrusted = 'A cell value: <img src="/no-such-image.png" onerror="grok.shell.info(\'ran\')"> **stays formatted**';

// Text the package ships may keep its HTML with `trusted: true`; never pass it for text from users, a model or data
let own = 'Click <i class="fas fa-play" style="color: var(--green-2)"></i> to run';

grok.shell.newView('Markdown example', [
  ui.markdown(document),
  ui.markdown(untrusted),
  ui.markdown(own, {trusted: true})
]);