/* eslint-disable max-len */
import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';
import {merge} from 'rxjs';

import {IFitChartData, IFitPoint, LogOptions} from '@datagrok-libraries/statistics/src/fit/fit-curve';
import {getStatistic} from '@datagrok-libraries/statistics/src/fit/fit-engine';
import {FitConstants} from '@datagrok-libraries/statistics/src/fit/const';
import {Viewport} from '@datagrok-libraries/utils/src/transform';

import {isNativeFormat} from './curve-converter';
import {applyUsableLogAxes, drawnViewportKey, drawnViewports, getOrCreateParsedChartData, substituteZeroes,
  toDrawnChartData} from './fit-chart-data';
import {calculateSeriesFit, getChartDataAggrStats} from './fit-statistics';
import {inflateScreenBounds} from './fit-layout';
import {isLegendVisible, legendTooltip, legendTooltipElement} from './fit-legend';

/** What a user does to a curve in the grid: toggling an outlier, hovering a point, opening the editor. */

export function setOutlier(gridCell: DG.GridCell, p: IFitPoint, seriesIdx: number, pointIdx: number, _data?: IFitChartData) {
  p.outlier = !p.outlier;
  // outlier toggling works only for native JSON format (no converter)
  if (isNativeFormat(gridCell.cell.column)) {
    const gridCellValue = JSON.parse(gridCell.cell.value) as IFitChartData;
    gridCellValue.series![seriesIdx].points[pointIdx].outlier = p.outlier;
    gridCell.cell.column.set(gridCell.cell.rowIndex, JSON.stringify(gridCellValue), true);
    grok.events.fireCustomEvent('fit-cell-outlier-toggle', {
      gridCell: gridCell,
      series: gridCellValue.series![seriesIdx],
      seriesIdx: seriesIdx,
      pointIdx: pointIdx,
    });
  }
  const columns = gridCell.grid.dataFrame.columns.byTags({'.sourceColumn': gridCell.cell.column.name});
  if (columns) {
    _data ??= getOrCreateParsedChartData(gridCell.cell);
    applyUsableLogAxes(_data);
    for (const column of columns) {
      const chartLogOptions: LogOptions = {logX: _data.chartOptions?.logX, logY: _data.chartOptions?.logY};
      const statName = column.tags['.statistics'];
      // resolved by name - the legacy seven-key shape has no ic50/pIC50/maxY slot
      let value: number | undefined;
      if (column.tags['.seriesAggregation'] !== null)
        value = getChartDataAggrStats(_data, column.tags['.seriesAggregation'], gridCell.cell)[statName];
      else if (column.tags['.seriesNumber'] === seriesIdx.toString())
        value = getStatistic(calculateSeriesFit(_data.series![seriesIdx], seriesIdx, chartLogOptions, gridCell.cell), statName);
      else
        continue;
      column.set(gridCell.cell.rowIndex, value ?? null);
    }
  }
}

export function inspectCurve(gridCell: DG.GridCell, size?: Partial<DG.Size>, rerenderOnChange: boolean = false): void {
  if (!gridCell.cell.value)
    return;

  const gridCellWidget = DG.GridCellWidget.fromGridCell(gridCell);
  gridCellWidget.root.style.removeProperty('aspectRatio');
  gridCellWidget.root.style.height = '100%';
  gridCellWidget.canvas.style.removeProperty('height');
  gridCellWidget.canvas.style.removeProperty('width');
  gridCellWidget.canvas.style.left = '18px';
  gridCellWidget.canvas.style.top = '18px';

  const dlg = ui.dialog({title: 'Edit chart'})
    .add(gridCellWidget.root)
    .show({resizable: true, width: size?.width ?? 500, height: size?.height ?? 430});
  dlg.getButton('CANCEL').textContent = 'Close';
  if (rerenderOnChange)
    dlg.sub(merge(gridCell.grid.dataFrame.onDataChanged, gridCell.grid.dataFrame.onMetadataChanged).subscribe(() => gridCellWidget.render()));
}

export function hitTest(at: {x: number, y: number}, point: IFitPoint, viewport: Viewport): boolean {
  const screenX = viewport.xToScreen(point.x);
  const screenY = viewport.yToScreen(point.y);
  const pxPerMarkerType = ((point.outlier ? FitConstants.OUTLIER_PX_SIZE : FitConstants.POINT_PX_SIZE) / 2) + FitConstants.OUTLIER_HITBOX_RADIUS;
  const pointRect = new DG.Rect(screenX - pxPerMarkerType, screenY - pxPerMarkerType,
    2 * pxPerMarkerType, 2 * pxPerMarkerType);
  return pointRect.containsPoint(new DG.Point(at.x, at.y));
}

/** The renderer's layout, as a shape: importing the renderer would make it and this module import each other. */
export type ChartLayOut = {layOutChart(screenBounds: DG.Rect, data: IFitChartData, gridCell?: DG.GridCell,
  fitIdentities?: (string | undefined)[], canvas?: HTMLCanvasElement): {viewport: Viewport}};

/** Where the chart is drawn: the viewport of its last drawing (laid out again only if there is none at these
 * bounds), and the points as the renderer places them, zero doses substituted. */
function drawnChart(layOut: ChartLayOut, screenBounds: DG.Rect, data: IFitChartData, gridCell?: DG.GridCell,
  drawn?: Viewport, fitIdentities?: (string | undefined)[]): {viewport: Viewport, shown: IFitChartData} {
  const last = gridCell?.cell?.column ? drawnViewports.get(drawnViewportKey(gridCell.cell)) : undefined;
  // the layout sorts the points, so it works on a copy
  const viewport = drawn ?? (last && last.screen.x === screenBounds.x && last.screen.y === screenBounds.y &&
    last.screen.width === screenBounds.width && last.screen.height === screenBounds.height ? last.viewport :
    layOut.layOutChart(screenBounds, toDrawnChartData(JSON.parse(JSON.stringify(data))), gridCell, fitIdentities,
      gridCell?.grid?.canvas).viewport);
  const zeroes = data.chartOptions?.allowXZeroes && data.chartOptions?.logX &&
    data.series?.some((series) => series.points.some((p) => p.x === 0));
  if (!zeroes)
    return {viewport, shown: data};
  const shown: IFitChartData = JSON.parse(JSON.stringify(data));
  substituteZeroes(shown);
  return {viewport, shown};
}

/** What the Context Panel shows for a curve cell: the cell itself, or why its curves cannot be shown. */
export function contextValue(gridCell: DG.GridCell, data: IFitChartData = getOrCreateParsedChartData(gridCell.cell, false)): any {
  for (const [message, condition] of Object.entries(FitConstants.CONDITION_MAP)) {
    if (condition(data.series))
      return ui.divText(message, {style: {color: 'red'}});
  }
  return gridCell;
}

export function handleClick(gridCell: DG.GridCell, e: MouseEvent, layOut: ChartLayOut): void {
  if (!gridCell.cell.value || !gridCell.cell.column)
    return;

  const data = getOrCreateParsedChartData(gridCell.cell, false);
  const value = contextValue(gridCell, data);
  // not frozen, as `grok.shell.o =` would: the freeze dropped a click on the next cell within a second,
  // and the Context Panel kept the previous cell's panes
  grok.shell.setCurrentObject(value, false);
  if (value !== gridCell)
    return;

  const screenBounds = inflateScreenBounds(gridCell.bounds);
  const {viewport, shown} = drawnChart(layOut, screenBounds, data, gridCell);

  for (let i = 0; i < data.series?.length!; i++) {
    if (data.series![i].connectDots || !data.series![i].clickToToggle || data.series![i].showPoints !== 'points' ||
      screenBounds.width < FitConstants.MIN_AXES_CELL_PX_WIDTH || screenBounds.height < FitConstants.MIN_AXES_CELL_PX_HEIGHT)
      continue;
    for (let j = 0; j < data.series![i].points.length!; j++) {
      const p = data.series![i].points[j];
      if (p.outlier && !data.series![i].showOutliers)
        continue;
      if (hitTest({x: e.offsetX, y: e.offsetY}, shown.series![i].points[j], viewport)) {
        setOutlier(gridCell, p, i, j, data);
        return;
      }
    }
  }
}

/** `renderer` is the base type on purpose - taking the concrete one back would make this module and
 * the renderer import each other. */
/** The tooltips a chart answers with, wherever it is drawn: a legend row it had to shorten, the rest
 * of a legend that did not fit, or the point under the pointer. */
export function chartTooltip(data: IFitChartData, screenBounds: DG.Rect, e: MouseEvent,
  offset: {x: number, y: number}, layOut: ChartLayOut, gridCell?: DG.GridCell, drawn?: Viewport,
  fitIdentities?: (string | undefined)[]): boolean {
  const {viewport, shown} = drawnChart(layOut, screenBounds, data, gridCell, drawn, fitIdentities);

  const legendRows = isLegendVisible(data, screenBounds) ?
    legendTooltip(data, viewport.screen, offset.x, offset.y) : null;
  if (legendRows !== null) {
    ui.tooltip.show(legendTooltipElement(legendRows), e.x + 16, e.y + 16);
    return true;
  }

  for (let i = 0; i < data.series?.length!; i++) {
    if (data.series![i].showPoints !== 'points')
      continue;
    for (let j = 0; j < data.series![i].points.length!; j++) {
      const p = data.series![i].points[j];
      if (p.outlier && !data.series![i].showOutliers)
        continue;
      if (hitTest(offset, shown.series![i].points[j], viewport)) {
        ui.tooltip.show(ui.divV([ui.divText(`${data.chartOptions?.xAxisName ?? 'x'}: ${DG.format(p.x, !data.chartOptions?.logX ? '#0.000' : 'scientific')}`),
          ui.divText(`${data.chartOptions?.yAxisName ?? 'y'}: ${DG.format(p.y, !data.chartOptions?.logY ? '#0.000' : 'scientific')}`)]), e.x + 16, e.y + 16);
        if (!data.series![i].connectDots && data.series![i].clickToToggle && screenBounds.width >= FitConstants.MIN_AXES_CELL_PX_WIDTH &&
          screenBounds.height >= FitConstants.MIN_AXES_CELL_PX_HEIGHT)
          document.body.style.cursor = 'pointer';
        return true;
      }
    }
  }
  return false;
}

/** `renderer` is the base type on purpose - taking the concrete one back would make this module and
 * the renderer import each other. */
export function handleMouseMove(gridCell: DG.GridCell, e: MouseEvent, renderer: DG.GridCellRenderer & ChartLayOut): void {
  if (!gridCell?.cell?.value)
    return;

  const screenBounds = inflateScreenBounds(gridCell.bounds);
  if (screenBounds.width < FitConstants.MIN_POINTS_AND_STATS_VISIBILITY_PX_WIDTH ||
    screenBounds.height < FitConstants.MIN_POINTS_AND_STATS_VISIBILITY_PX_HEIGHT) {
    const canvas = ui.canvas(300, 200);
    renderer.render(canvas.getContext('2d')!, 0, 0, 300, 200, gridCell, null as any);
    ui.tooltip.show(ui.divV([canvas]), e.x, e.y);
  }

  const data = getOrCreateParsedChartData(gridCell?.cell);

  if (screenBounds.width >= FitConstants.MIN_POINTS_AND_STATS_VISIBILITY_PX_WIDTH &&
    screenBounds.height >= FitConstants.MIN_POINTS_AND_STATS_VISIBILITY_PX_HEIGHT) {
    if (chartTooltip(data, screenBounds, e, {x: e.offsetX, y: e.offsetY}, renderer, gridCell))
      return;
    ui.tooltip.hide();
  }
  document.body.style.cursor = 'default';
}
