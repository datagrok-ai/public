/** See core/docs/AUDIT_LOGGING.md for cross-cutting documentation. */
import {LOG_LEVEL} from './const';
import {toDart} from './wrappers';
import {Package} from './entities';
import {IDartApi} from "./api/grok_api.g";
import dayjs from "dayjs";

const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

export type LogMessage = {level: LOG_LEVEL, message: string, params?: object, type?: string, stackTrace?: string, auditType?: string, time?: any};

type LoggerPutCallback = (logRecord: LogMessage) => void;

/** A captured console line; [time] is in ms since epoch.
 * @internal */
export type ConsoleLine = {time: number, message: string};

const activeSlices = new Set<ConsoleSlice>();

/** The console lines around one moment, see {@link Logger.sliceAround}.
 * @internal */
export class ConsoleSlice {
  readonly from: number;
  readonly to: number;
  private readonly _lines: ConsoleLine[];

  constructor(from: number, to: number, lines: ConsoleLine[]) {
    this.from = from;
    this.to = to;
    this._lines = lines;
    if (Date.now() <= to)
      activeSlices.add(this);
  }

  /** The lines dated within [from]..[to]: those kept when the slice was taken, then those logged until [to]. */
  get lines(): ConsoleLine[] {
    if (Date.now() > this.to)
      activeSlices.delete(this);
    return this._lines;
  }

  /** @internal */
  static append(line: ConsoleLine, now: number): void {
    for (const slice of activeSlices) {
      if (now > slice.to)
        activeSlices.delete(slice);
      else if (line.time >= slice.from && line.time <= slice.to)
        slice._lines.push(line);
    }
  }
}


export class Logger {
  putCallback?: LoggerPutCallback;
  private readonly dart: any;
  private static consoleLogs: ConsoleLine[] = [];
  /** When each of [consoleLogs] was logged, tracked once the platform opts in; their own [time] is parsed from
   * the message and may be anything. */
  private static consoleArrivals: number[] = [];
  private static keepMs: number | null = null;

  constructor(putCallback?: LoggerPutCallback, options?: {staticLogger?: boolean, params?: object, dartLogger?: any}) {
    this.putCallback = putCallback;
    if (options?.staticLogger != true)
      this.dart = options?.dartLogger ?? api.grok_GetLogger(toDart(options?.params));
  }

  static create(options?: {params: object}) {
    return new Logger(undefined, {params: options?.params});
  }

  static getStatic() {
    return new Logger(undefined, {staticLogger: true});
  }

  static translateStackTrace(stackTrace: string): Promise<string> {
     return api.grok_Log_TranslateStackTrace(stackTrace);
  }

  /** @deprecated Use {@link audit} (or {@link info}/{@link error} for plain log lines); this is `audit` under an old name. Removed in 1.29. */
  log(message: string, params: object, type: string = 'log'): void {
    this._log({level: LOG_LEVEL.AUDIT, message, params, type});
  }

  /** Reports audit record to Datagrok **/
  audit(message: string, params?: object, type: string = 'log'): void {
    this._log({level: LOG_LEVEL.AUDIT, message, params, type});
  }

  /** Reports usage record to Datagrok **/
  usage(message: string, params?: object, type: string = 'usage'): void {
    this._log({level: LOG_LEVEL.USAGE, message, params, type});
  }

  /** Reports info record to Datagrok **/
  info(message: string, params?: object): void {
    this._log({level: LOG_LEVEL.INFO, message, params});
  }

  /** Reports debug record to Datagrok **/
  debug(message: string, params?: object): void {
    this._log({level: LOG_LEVEL.DEBUG, message, params});
  }

  /** Reports warning record to Datagrok **/
  warning(message: string, params?: object): void {
    this._log({level: LOG_LEVEL.WARNING, message, params});
  }

  /** Reports error record to Datagrok **/
  error(message: any, params?: object, stackTrace?: string): void {
    if (message instanceof Error) {
      stackTrace ??= message.stack;
      message = message.message;
    }
    this._log({level: LOG_LEVEL.ERROR, message, params, stackTrace});
  }

  _log(msg: LogMessage) {
    if (this.putCallback != null)
      this.putCallback(msg);
    if (msg.level === LOG_LEVEL.ERROR)
      msg.stackTrace ??= new Error().stack;
    api.grok_Log(this.dart, msg.level, msg.message, toDart(msg.params), msg.type, msg.stackTrace);
  }

  static getConsoleOutput(): string {
    this.pruneConsoleOutput(Date.now());
    return JSON.stringify(this.consoleLogs, null, 2);
  }

  /** From now on keeps only the console lines logged in the last [keepMs], or every line when null; an error
   * report reads the lines around its error from the {@link sliceAround} the error took. Returns the previous
   * [keepMs]. Called by the platform.
   * @internal */
  static useErrorSlices(keepMs: number | null): number | null {
    const previous = this.keepMs;
    const now = Date.now();
    if (keepMs == null)
      this.consoleArrivals = [];
    else if (previous == null)
      this.consoleArrivals = this.consoleLogs.map(() => now);
    this.keepMs = keepMs;
    this.pruneConsoleOutput(now);
    return previous;
  }

  /** The console lines dated from [time] - [before] to [time] + [after] (ms since epoch): the kept ones, and those
   * logged until [time] + [after]. Called by the platform for each reportable error.
   * @internal */
  static sliceAround(time: number, before: number = 30000, after: number = 5000): ConsoleSlice {
    const from = time - before;
    const to = time + after;
    return new ConsoleSlice(from, to, this.consoleLogs.filter((line) => line.time >= from && line.time <= to));
  }

  private static pruneConsoleOutput(now: number): void {
    if (this.keepMs == null)
      return;
    const since = now - this.keepMs;
    let cut = 0;
    while (cut < this.consoleArrivals.length && this.consoleArrivals[cut] <= since)
      cut++;
    this.consoleLogs.splice(0, cut);
    this.consoleArrivals.splice(0, cut);
  }

  static interceptConsoleOutput(): void {
    const regex = new RegExp('(?:\\d{4}-\\d{2}-\\d{2})?(?:[ T]\\d{2}:\\d{2}:\\d{2})?[.,]\\d{3}');
    const intercept = (f: (message?: any, ...optionalParams: any[]) => void) => {
      const std = f.bind(console);
      return (...args: any[]) => {
        try {
          let message = args.map((x) => `${x}`).join(' ');
          let time = dayjs().utc().valueOf();
          if (regex.test(message)) {
            const result = regex.exec(message);
            if (result && result.length > 0) {
              time = dayjs(result[0]).utc().valueOf();
              message = message.replace(regex, '');
            }
          }
          const line = {'time': time, 'message': message};
          const now = Date.now();
          this.consoleLogs.push(line);
          ConsoleSlice.append(line, now);
          if (this.keepMs != null) {
            this.consoleArrivals.push(now);
            // Pruning only once the oldest line is twice the kept span old runs at most once per span: O(1) a line.
            if (this.consoleArrivals[0] <= now - 2 * this.keepMs)
              this.pruneConsoleOutput(now);
          }
        } catch (_) {}
        std(...args);
      }
    };

    console.log = intercept(console.log);
    console.info = intercept(console.info);
    console.warn = intercept(console.warn);
    console.error = intercept(console.error);
  }

  static set autoReportOptions(options: {[key: string]: any}) {
    api.grok_Set_AutoReport_Options(toDart(options));
  }
}


export class PackageLogger extends Logger {
  private package: Package;

  constructor(_package: Package) {
    super();
    this.package = _package;
  }

  _log(msg: LogMessage) {
    msg.params ??= {};
    //@ts-ignore
    msg.params['package'] = this.package.dart;
    //@ts-ignore
    msg.params['packageName'] = this.package.name;
    super._log(msg);
  }
}

