export {asDartInput, dartInputFor, DartInput} from './inputs/input-bridge.js';
export type {DartInputOptions, PropertyInputBuilder} from './inputs/input-bridge.js';
export {columnInput, tableInput, tablesInput, ColumnPicker} from './inputs/pickers.js';
export type {ColumnInputOptions, ColumnPickerOptions} from './inputs/pickers.js';
export {ObjectForm, propertyForm, objectForm, inputForProperty, kindOf, PlatformInputs} from './forms/object-form.js';
export type {IProperty} from '../core/property-like.js';
export type {PropertySource, ObjectFormOptions, FieldOverride,
  PropertyInputOptions, InputFactory} from './forms/object-form.js';
export {propertyEditor, PropertyEditor} from './forms/property-editor.js';
export type {PropertyEditorOptions} from './forms/property-editor.js';
export {fromDartInput, PlatformInput} from './inputs/from-dart-input.js';
export type {DartInputLike} from './inputs/from-dart-input.js';
export {userInput, userPick} from './inputs/user-input.js';
export {groupInput, groupPick, groupIcon} from './inputs/group-input.js';
export type {GroupInputOptions} from './inputs/group-input.js';
export {dapiSource, dapiPager, sanitizeFilterValue} from './entities/dapi-source.js';
export type {DapiSourceLike, DapiSourceOptions, DapiPagerSourceLike, DapiPagerOptions} from './entities/dapi-source.js';
export {handlerRenderer, HandlerRenderer, chip, EntityChip, entityCard, EntityCard, entityInput}
  from './entities/entity.js';
export type {ChipOptions, EntityInputOptions} from './entities/entity.js';
export {functionsBrowser} from './entities/functions-browser.js';
export type {DgFunctionsBrowserOptions} from './entities/functions-browser.js';
export {funcCallHistoryBrowser, FuncCallHistoryBrowser} from './entities/func-call-history-browser.js';
export type {FuncCallHistoryBrowserOptions} from './entities/func-call-history-browser.js';
export {Editors} from './forms/editors.js';
export type {EditorRule} from './forms/editors.js';
export {moleculeInput, moleculeRenderer} from './inputs/molecule.js';
export type {MoleculeRendererOptions} from './inputs/molecule.js';
export {functionInput, FunctionInput} from './inputs/function-input.js';
export type {FunctionInputOptions} from './inputs/function-input.js';
export {funcCallInput, FuncCallInput} from './inputs/func-call-input.js';
export type {FuncCallInputOptions} from './inputs/func-call-input.js';
export {metaInput} from './inputs/meta-input.js';
export type {MetaInputOptions} from './inputs/meta-input.js';
export {fileInput, FileInput} from './inputs/file-input.js';
export {spaceInput, SpaceInput} from './inputs/space-input.js';
export type {SpaceInputOptions} from './inputs/space-input.js';
export {SpaceTree, createSpace, spaceHasName, entityName, recentSpaces, rememberSpace} from './spaces/spaces.js';
export type {SpaceEntry} from './spaces/spaces.js';
export {saveToSpace, openFromSpace, SpaceBrowser} from './spaces/space-dialogs.js';
export {spaceSaveRow, spaceSaveRowFor, SPACE_TOOLTIP} from './spaces/space-save-row.js';
export type {SpaceSaveRowOptions} from './spaces/space-save-row.js';
export type {SpaceSaveRow, SpaceSaveTarget} from './spaces/space-save-row.js';
export type {SaveToSpaceOptions, SaveToSpaceValues, SpaceBrowserOptions, OpenFromSpaceOptions}
  from './spaces/space-dialogs.js';
export type {FileInputOptions, FileInputMode} from './inputs/file-input.js';
export {filesInput, FilesInput} from './inputs/files-input.js';
export type {FilesInputOptions} from './inputs/files-input.js';
export {rsaInput, RsaInput} from './inputs/rsa-input.js';
export type {RsaInputOptions} from './inputs/rsa-input.js';
export {columnRenderer, ColumnRenderer} from './entities/column-renderer.js';
export {columnsInput, ColumnsInput, columnsMapInput, ColumnsMapInput, aggregatedColumnsInput,
  AggregatedColumnsInput, aggregationsFor, defaultAggregation} from './inputs/columns.js';
export type {ColumnsInputOptions, ColumnsMapInputOptions, ColumnKey, ColumnAggregation,
  AggregatedColumnsInputOptions} from './inputs/columns.js';
export {ViewHost} from './shell/view-host.js';
export type {ViewSignals, ViewHostOptions, ViewContent, ViewDockOptions, ChromeItem} from './shell/view-host.js';
export {host, isView} from './shell/host.js';
export {Platform} from './shell/platform.js';
export {TableViewChrome} from './shell/table-view-chrome.js';
export type {RibbonOptions, RibbonAction, RibbonButton, ChromeCrumbs} from './shell/table-view-chrome.js';
export {SpecNodeRef, SpecNodesRef, specTree, brokenCount, nodeLabel, idPath} from './designer/node-ref.js';
export type {SpecTree} from './designer/node-ref.js';
export {registerSpecNodeHandler} from './designer/handler.js';
export {Palette} from './designer/palette.js';
export {Tray, sourceNode, funcSourceNode} from './designer/tray.js';
export type {TrayOptions} from './designer/tray.js';
export {accepts, resolveDrop} from './designer/dnd.js';
export type {DropRect, DropTarget} from './designer/dnd.js';
export {makeDesignerDroppable, readDrop, dropNode, funcRef, tabularExtensions, OPEN_FILE}
  from './designer/drop.js';
export type {DropItem, DropReading, DesignerDropOptions} from './designer/drop.js';
export {designerView, SpecDesigner} from './designer/view.js';
export type {DesignerViewOptions} from './designer/view.js';
export {SAMPLES} from './designer/samples.js';
export {loadGallery, saveToGallery, listGallery, GALLERY_KEY} from './designer/gallery.js';
export {bindTree} from './designer/bind-model.js';
export type {BindTreeNode} from './designer/bind-model.js';
export {bindPicker, bindGroups, bindRows} from './designer/bind-picker.js';
export type {BindGroup, BindRows} from './designer/bind-picker.js';
export {funcPicker, funcEntries, filterFuncs, paramProps, paramValues, eventEntry, eventPick}
  from './designer/func-picker.js';
export type {FuncEntry, FuncLike, FuncPick, FuncPickerOptions} from './designer/func-picker.js';
export {sourceStatus, statusText, refreshSource} from './designer/source-status.js';
export type {SourceStatus} from './designer/source-status.js';
export {platformContext} from './shell/spec-context.js';
export {FilterSchemas, filterRenderer, filterRef, frameLike, toBitSet} from './filter/index.js';
export type {DataFrameFilterSchema} from './filter/index.js';
// side-effect only: filling `backends` is what makes the data sources work in the platform
import './shell/source-backends.js';
// side-effect only: on a platform page u2's notifications go into the platform's balloon stack
import './shell/balloons.js';

import * as DG from 'datagrok-api/dg';
import {Observable} from 'rxjs';
import {Scope, debug} from '../core/scope.js';
import {signal, ReadonlySignal, rawEffect} from '../core/signals.js';
import {Ownership} from '../core/owner.js';
import type {Owner} from '../core/owner.js';
import {PlatformInputs} from './forms/object-form.js';
import {FileInput} from './inputs/file-input.js';

// the schema-driven router keeps loading without the platform, so the editors that need it are
// wired here instead of imported there
PlatformInputs.register('file', (prop, options) => new FileInput(options));

/** Mirrors an rxjs observable into a signal, unsubscribed when `owner` goes (whoever is building by default). */
export function toSignal<T>(observable: Observable<T>, initial: T, options?: {owner?: Owner}): ReadonlySignal<T> {
  const s = signal(initial);
  Ownership.scopeOf(options?.owner, 'toSignal()').subscribe(observable, (v) => s.value = v);
  return s;
}

/** Exposes a signal as an rxjs observable (emits current value on subscribe).
 * The dual event surface: new code binds signals, old code subscribes — no migration. */
export function toObservable<T>(source: ReadonlySignal<T>): Observable<T> {
  return new Observable<T>((observer) => rawEffect(() => observer.next(source.value)));
}

/** Live u2 scopes vs platform-registered widgets — the leak detector's report — plus the pending
 * timers and global listeners `debug` tracks (0 while tracking is off). After a view with u2
 * content closes, every number must return to its baseline; the platform's own registry keeps a
 * few shell-chrome widgets per closed view, u2 or not. */
export function leakReport(): {liveScopes: number, liveWidgets: number, timers: number, listeners: number} {
  return {liveScopes: Scope.liveCount, liveWidgets: DG.Widget.getAll().length,
    timers: debug.timers().length, listeners: debug.listeners().length};
}
export {viewerOf, viewerControl, REPOINTING} from './viewers/viewer-control.js';
export type {Bindable, TableRef} from './viewers/viewer-control.js';
export {viewers, viewerSettings} from './viewers/viewers.js';
export {registerPlatformViewers, registerPlatformComponents, kebab, toSpecProp, VIEWER_USAGE}
  from './viewers/registrations.js';
export {VIEWER_SAMPLES, platformSamples} from './viewers/samples.js';
export {CONTROL_COLOR, MUTED_COLOR, groupHue, groupSlots, slotsAfter, treatedColors, groupColors, colorGroups,
  copyColors} from './viewers/group-colors.js';
export type {GroupColors, GroupSlots, GroupColorOptions} from './viewers/group-colors.js';
export {funcForm, FuncCallForm} from './funcs/func-form.js';
export type {FuncFormOptions, FuncCallLike, FuncCallParamLike} from './funcs/func-form.js';
export {applyHistory, applyHistoryById, materializeInputs} from './funcs/func-history.js';
export {TableInput} from './inputs/pickers.js';
export type {InputAction, TableInputOptions} from './inputs/pickers.js';
export {ColumnInput} from './inputs/column-combo.js';
export type {ColumnInputOptions2} from './inputs/column-combo.js';
export {messageInput, userMentionProvider, USER_TOKEN} from './inputs/message-input.js';
export type {MessageInputOptions, MentionProvider} from '../components/inputs/message-input.js';
export {registerControlInspector, controlProperties, controlPropDescriptors, disposePanel,
  controlAt, noControl} from './shell/control-inspector.js';
export {collectionSelection} from './shell/collection-selection.js';
export {ViewSync, mountView, under} from './shell/view-sync.js';
export type {ViewState, ViewSyncHost, ViewMountOptions} from './shell/view-sync.js';
