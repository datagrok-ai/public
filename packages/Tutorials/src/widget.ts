/* Do not change these import lines. Datagrok will import API library in exactly the same manner */
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import * as DG from 'datagrok-api/dg';
import {TutorialRunner} from './tutorial-runner';
import {openTutorialsView} from './tutorials-view';
import '../css/tutorial.css';

export class TutorialWidget extends DG.Widget {
  get type(): string {
    return 'TutorialWidget';
  }

  caption: string;
  order: string;
  totalTracks: number = 0;
  totalTutorials: number = 0;
  totalCompleted: number = 0;
  totalProgress: number = 0;

  runners: TutorialRunner[];

  constructor(...runners: TutorialRunner[]) {
    super(ui.panel([], 'tutorial-widget'));

    this.runners = runners;
    const tracksRoot = ui.div([]);

    (async () => {
      this.totalTracks = runners.length;
      let i = 0;

      while (i < this.totalTracks) {
        await runners[i].track.updateStatus();
        const complete = runners[i].track.completed;
        const total = runners[i].track.tutorials.length;
        this.totalTutorials += total;
        this.totalCompleted += complete;
        this.totalProgress = 100 / this.totalTutorials * this.totalCompleted;

        const trackRoot = ui.divH([
          ui.divText(runners[i].track.name, 'widget-tutorial-track-name'),
          ui.divText(String(complete) + ' / ' + String(total), 'widget-tutorial-track-progress'),
        ], 'widget-tutorial-track-body');

        const track = runners[i].track;
        // on Home, a click that reaches the view's root makes Home current again
        trackRoot.addEventListener('click', (e) => {
          e.stopPropagation();
          openTutorialsView(runners.map((r) => r.track), track);
        });

        tracksRoot.append(ui.divV([
          trackRoot,
          ui.div([], {
            style: {
              position: 'absolute',
              width: String(total === 0 ? 0 : Math.round(100 / total * complete)) + '%',
              backgroundColor: 'rgba(32, 131, 213, 0.15)',
              height: '100%',
            },
          }),
        ], 'widget-tutorial-track'));
        i++;
      }
    })();

    this.root.append(ui.divV([
      tracksRoot,
    ], 'tutorial'));

    // properties
    this.caption = super.addProperty('caption', DG.TYPE.STRING, 'Tutorials');
    this.order = super.addProperty('order', DG.TYPE.STRING, '8');
  }
}
