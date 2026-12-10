import * as DG from 'datagrok-api/dg';
import * as ui from 'datagrok-api/ui';
import * as grok from 'datagrok-api/grok';
// import {PlateWidget} from './plate-widget';
import {GridColumn, x} from 'datagrok-api/dg';
import {Plate} from './plate';
import {PlateWidget} from './plate-widget/plate-widget';

export class PlateCellHandler extends DG.ObjectHandler {
  get type(): string { return 'Plate'; }

  isApplicable(x: any): boolean {
    return x instanceof DG.GridCell && x.cellType === 'Plate';
  }

  getGridCellRenderer(): DG.GridCellRenderer | null {
    return new PlateGridCellRenderer();
  }
}


@grok.decorators.cellRenderer({cellType: 'Plate', name: 'PlateGridCellRenderer'})
export class PlateGridCellRenderer extends DG.GridCellRenderer {
  private _plateWidget?: PlateWidget;

  /** Built on the first render: the platform creates renderers on registration, long before any plate is shown. */
  get plateWidget(): PlateWidget { return this._plateWidget ??= PlateWidget.renderingInstance(); }

  get name(): string { return 'Plate'; }
  get cellType(): string { return 'Plate'; }

  getDefaultSize(_gridColumn: GridColumn) { return {width: 240, height: 160}; }

  // eslint-disable-next-line max-len
  render(g: CanvasRenderingContext2D, x: number, y: number, w: number, h: number, gridCell: DG.GridCell<DG.DataFrame | null>, _cellStyle: DG.GridCellStyle) {
    if (gridCell.value == null) {
      g.fillStyle = 'white';
      g.fillRect(x, y, w, h);
      return;
    }
    if (w < 35 || h < 35)
      return;

    this.plateWidget.plate = Plate.fromTableByRow(gridCell.value!);
    this.plateWidget.grid.props.colHeaderHeight = h > 120 ? 16 : 0;
    this.plateWidget.grid.props.showRowHeader = w > 100;

    this.plateWidget.grid.render(g, new DG.Rect(x, y, w, h).cutTop(Math.min(h / 20, 5)).cutRight(Math.min(w / 20, 5)));
  }

  hasContextValue(gridCell: DG.GridCell): boolean { return gridCell.value != null; }

  async getContextValue(gridCell: DG.GridCell): Promise<any> {
    const pw = PlateWidget.detailedView(Plate.fromTableByRow(gridCell.value!), false);
    pw.grid.root.style.maxHeight = '300px';
    pw.root.style.flexDirection = 'column';
    pw.grid.root.style.width = 'unset';
    return pw.root;
  }
}
