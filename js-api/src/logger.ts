/** See core/docs/AUDIT_LOGGING.md for cross-cutting documentation. */
import {LOG_LEVEL} from './const';
import {toDart} from './wrappers';
import {Package} from './entities';
import {IDartApi} from "./api/grok_api.g";
import dayjs from "dayjs";

const api: IDartApi = (typeof window !== 'undefined' ? window : global.window) as any;

export type LogMessage = {level: LOG_LEVEL, message: string, params?: object, type?: string, stackTrace?: string, auditType?: string, time?: any};

type LoggerPutCallback = (logRecord: LogMessage) => void;


export class Logger {
  putCallback?: LoggerPutCallback;
  private readonly dart: any;
  private static consoleLogs: {time: number, message: string}[] = [];
  /** Error reports read the console lines of the 35 s around an error: the newest 1000 of the last 10 minutes are kept */
  private static readonly MAX_CONSOLE_LOGS = 1000;
  private static readonly CONSOLE_LOGS_MS = 10 * 60 * 1000;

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
    return JSON.stringify(this.consoleLogs, null, 2);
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
          this.consoleLogs.push({'time': time, 'message': message});
          const oldest = Date.now() - Logger.CONSOLE_LOGS_MS;
          while (this.consoleLogs.length > Logger.MAX_CONSOLE_LOGS || (this.consoleLogs.length > 0 && this.consoleLogs[0].time < oldest))
            this.consoleLogs.shift();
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

