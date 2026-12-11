import {LoopProgress} from '../engines/engine-calls';
import {Leader} from './search';

/** The search's percent of Find's bar; the found models' training takes the rest, each model an equal part. */
const SEARCH_PERCENT = 90;

/** How the found models' training reports: before it, the leaders in the order they train; then each one's share
 * done (0-1), 1 once it ended, failed or not. */
export interface FinalistsProgress {
  readonly canceled: boolean;
  start(leaders: Leader[]): void;
  step(index: number, done: number): void;
}

export const NO_FINALISTS_PROGRESS: FinalistsProgress = {canceled: false, start: () => {}, step: () => {}};

/** Find best model's progress as one task, `<title> (<n>%)`: the search's own percent mapped to the first
 * {@link SEARCH_PERCENT} of the bar, the found models' training to the rest; the bar never moves backwards. */
export class FindProgress {
  phase: 'search' | 'finalists' = 'search';
  private percent = 0;
  private count = 0;

  constructor(private readonly loop: LoopProgress, private readonly title: string) {}

  get search(): LoopProgress {
    const loop = this.loop;
    return {get canceled() {
      return loop.canceled;
    }, update: (percent) => this.show(SEARCH_PERCENT * percent / 100)};
  }

  get finalists(): FinalistsProgress {
    const loop = this.loop;
    return {get canceled() {
      return loop.canceled;
    }, start: (leaders) => {
      this.count = leaders.length;
      this.phase = 'finalists';
      this.show(SEARCH_PERCENT);
    }, step: (index, done) =>
      this.show(SEARCH_PERCENT + (100 - SEARCH_PERCENT) * (index + done) / Math.max(1, this.count))};
  }

  private show(percent: number): void {
    this.percent = Math.min(100, Math.max(this.percent, percent));
    this.loop.update(this.percent, `${this.title} (${Math.floor(this.percent)}%)`);
  }
}
