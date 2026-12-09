import $ from 'cash-dom';
import * as dayjs from 'dayjs';
import utc from 'dayjs/plugin/utc';
dayjs.extend(utc);

import * as wu from 'wu';

export * from './src/interfaces/d4';
export * from './src/const';
export * from './src/events';
export * from './src/dapi';
export * from './src/domains';
export * from './src/domains-ui';
export * from './src/ui/domains/domains-editor';
export * from './src/ui/domains/domains-session';
export * from './src/dataframe';
export * from './src/entities';
export * from './src/api/ddt.api.g';
export * from './src/api/grok_shared.api.g';
export * from './src/api/d4.api.g';
export * from './src/shell';
export * from './src/functions';
export * from './src/grid';
export * from './src/color';
export * from './src/widgets';
export * from './src/views/view';
export * from './src/views/card_view';
export * from './src/views/files_view';
export * from './src/views/space_view';
export * from './src/views/multi_view';
export * from './src/viewer';
export * from './src/docking';
export * from './src/wrappers_impl';
export * from './src/ui/wizard';
export {ObjectHandler, EntityMetaDartProxy} from './ui';
export * from './src/sticky_meta';
export * from './src/meta';
export * from './src/data';
export * from './src/helpers';
export * from './src/logger';

export * from './src/chem';
export * from './src/ml';
export * from './src/utils';
export * from './src/proxies';
export * from './src/utils_convert';

export {AIChat, AIEngine} from './src/ai';
export type {AIAttachment, AIChatOptions, AIRunOptions, AIResult, AIUsage, AIStream, AITurnEvent} from './src/ai';

export * as U2 from './src/u2core/index.js';
export {BitArray} from './src/u2core/bit-array.js';
export type {BitPredicate} from './src/u2core/bit-array.js';

import * as grok from './grok';
import * as ui from './ui';

// Not on DOM-ready: the client can evaluate a package's bundle, which reads these, before DOMContentLoaded
(<any>window).$ = $;
(<any>window).dayjs = dayjs;
(<any>window).wu = wu;
(<any>window).grok = grok;
(<any>window).ui = ui;

$(function () {
  window.addEventListener("error", function (e) {
    if (e.error?.message == '[object ProgressEvent]')
      return;
    if ((<any>window).grok_Unhandled_Error != undefined) {
      e.preventDefault();
      e.stopPropagation();
      (<any>window).grok_Unhandled_Error(e.error?.message ?? e.error ?? e.message ?? e, e.error?.stack ?? (<any>e)['$thrownJsError']?.stack);
    }
  });
  window.addEventListener("unhandledrejection", function(e) {
    if ((<any>window).grok_Unhandled_Error == undefined)
      return;
    e.preventDefault();
    e.stopPropagation();
    (<any>window).grok_Unhandled_Error(e.reason ?? e, e.reason?.stack ?? (<any>e.reason)?.['$thrownJsError']?.stack);
  });

});

// [test] sdlc-affected-tests: a probe for the served js-api, never merged
export const SDLC_PROBE = 'sdlc-probe-4852';
