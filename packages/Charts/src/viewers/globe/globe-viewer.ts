import * as DG from 'datagrok-api/dg';
import * as grok from 'datagrok-api/grok';
import * as ui from 'datagrok-api/ui';

import * as THREE from 'three';
import ThreeGlobe from 'three-globe';
import {OrbitControls} from 'three/examples/jsm/controls/OrbitControls.js';
import {scaleLinear, scaleSqrt, scaleSequential, interpolateYlOrRd, ScaleLinear} from 'd3';

import {Observable} from 'rxjs';

import {_package} from '../../package';
import {ERROR_CLASS, MessageHandler, RenderSignals, subscribeToColumnRemoval} from '../../utils/utils';


@grok.decorators.viewer({
  name: 'Globe',
  description: 'Creates a globe viewer',
  icon: 'icons/globe-viewer.svg',
})
export class GlobeViewer extends DG.JsViewer {
  latitudeColumnName: string;
  longitudeColumnName: string;
  magnitudeColumnName: string;
  colorByColumnName: string;
  pointRadius: number;
  pointAltitude: number;
  autorotation: boolean;

  rScale: ScaleLinear<number, number, never>;
  points: any;
  initialized: boolean;

  globe?: ThreeGlobe;
  width?: number;
  height?: number;

  renderer?: THREE.WebGLRenderer;
  scene?: THREE.Scene;
  camera?: THREE.PerspectiveCamera;
  orbControls?: OrbitControls;
  animationFrameId?: number;

  // three-globe hides its scene until the globe image has loaded, and digests `pointsData` on a 1 ms
  // debounce, binding each point to its mesh as `__threeObj`
  private signals = new RenderSignals(() => this.renderError === null && this.globe !== undefined &&
    (!this.ready || this.points.some((d: any) => !d.__threeObj)), 120);

  get onRendered(): Observable<void> {return this.signals.rendered;}

  get isRenderPending(): boolean {return this.signals.pending;}

  get renderError(): string | null {return MessageHandler._getMessage(this.root);}

  private get ready(): boolean {return this.globe?.children[0]?.visible === true;}

  getWidgetStatus(): DG.IWidgetStatus {
    const error = this.renderError;
    const canvas = this.renderer?.domElement;
    // a point whose color value is missing gets a transparent color and a hidden mesh
    let points = 0;
    if (error === null && this.ready) {
      this.globe!.traverse((obj: any) => {
        if (obj.__globeObjType === 'point' && obj.visible)
          points++;
      });
    }
    return {
      parts: canvas?.isConnected ? {root: this.root, canvas} : {root: this.root},
      hitAreas: {}, values: {points}, shortcuts: {}, events: [], description: null, error,
    };
  }

  constructor() {
    super();
    // Properties
    const numerical = {columnTypeFilter: DG.COLUMN_TYPE_FILTER.NUMERICAL_NO_DATE_TIME};
    this.latitudeColumnName = this.string('latitudeColumnName', null, numerical);
    this.longitudeColumnName = this.string('longitudeColumnName', null, numerical);
    this.magnitudeColumnName = this.string('magnitudeColumnName', null, numerical);
    this.colorByColumnName = this.string('colorByColumnName', null, numerical);
    this.pointRadius = this.float('pointRadius', 15);
    this.pointAltitude = this.float('pointAltitude', 50);
    this.autorotation = this.bool('autorotation', true);
    this.addRowSourceAndFormula();

    this.rScale = scaleLinear([0, 100], [0, 1]);
    this.points = [];
    this.initialized = false;
  }

  init() {
    this.globe = new ThreeGlobe()
      .globeImageUrl(`${_package.webRoot}img/globe/earth-blue-marble.jpg`)
      .bumpImageUrl(`${_package.webRoot}img/globe/earth-topology.png`);

    this.width = this.root.parentElement!.clientWidth;
    this.height = this.root.parentElement!.clientHeight;

    this.renderer = new THREE.WebGLRenderer({alpha: true});
    this.renderer.domElement.style.backgroundImage = `url(${_package.webRoot}img/globe/night-sky.png)`;
    this.renderer.setSize(this.width, this.height);
    if (this._testColumns())
      this.root.appendChild(this.renderer.domElement);

    this.scene = new THREE.Scene();
    this.scene.add(this.globe);
    this.scene.add(new THREE.AmbientLight(0xbbbbbb));
    this.scene.add(new THREE.DirectionalLight(0xffffff, 0.6));

    this.camera = new THREE.PerspectiveCamera(50, this.width / this.height);
    this.camera.position.z = 500;

    this.orbControls = new OrbitControls(this.camera, this.renderer.domElement);
    this.orbControls.minDistance = 101;
    this.orbControls.rotateSpeed = 1.5;
    this.orbControls.zoomSpeed = 0.8;
    this.orbControls.autoRotate = true;
    this.orbControls.autoRotateSpeed = 2.2;

    const animate = () => {
      this.orbControls!.update();
      this.renderer!.render(this.scene!, this.camera!);
      this.animationFrameId = requestAnimationFrame(animate);
    };
    animate();

    this.initialized = true;
  }

  onTableAttached() {
    this.init();
    this.filter = this.dataFrame.filter;
    // only stored int and double columns have the raw data the globe reads
    const numCols = this.dataFrame.columns.toList().filter((col) => GlobeViewer.isNumerical(col));
    let longitudeColName = numCols.find((col) => col.semType === DG.SEMTYPE.LONGITUDE)?.name;
    if (!longitudeColName) {
      const longColNames = numCols.filter((col) => ['long', 'lon', 'lng', 'longitude', 'x']
        .some((name) => col.name.toLowerCase().includes(name)));
      if (longColNames.length !== 0)
        longitudeColName = longColNames[0].name;
    }
    let latitudeColName = numCols.find((col) => col.semType === DG.SEMTYPE.LATITUDE)?.name;
    if (!latitudeColName) {
      const latColNames = numCols.filter((col) => ['lat', 'ltt', 'latitude', 'y']
        .some((name) => col.name.toLowerCase().includes(name)));
      if (latColNames.length !== 0)
        latitudeColName = latColNames[0].name;
    }
    this.longitudeColumnName = longitudeColName || '';
    this.latitudeColumnName = latitudeColName || '';
    if (!this.longitudeColumnName) grok.shell.warning('Cannot find longitude column!');
    if (!this.latitudeColumnName) grok.shell.warning('Cannot find latitude column!');

    let magnitudeColName = numCols.find((col) => col.semType === 'Magnitude')?.name;
    if (!magnitudeColName) {
      const magnColNames = numCols.filter((col) => ['magn', 'mag', 'mgn', 'magnitude', 'z']
        .some((name) => col.name.toLowerCase().includes(name)));
      if (magnColNames.length !== 0)
        magnitudeColName = magnColNames[0].name;
    }
    this.magnitudeColumnName = magnitudeColName || '';
    if (!magnitudeColName) {
      this.magnitudeColumnName = this.numColumnNames()[0] ?? '';
      grok.shell.info(`Cannot find magnitude column, use ${this.magnitudeColumnName} column instead`);
    }
    // By default, beam color and size depend on the same column
    this.colorByColumnName = this.magnitudeColumnName;
    this.subs.push(this.signals.debounce(this.dataFrame.selection.onChanged, 50).subscribe((_) => this.render()));
    this.subs.push(this.signals.debounce(this.dataFrame.filter.onChanged, 100).subscribe((_) => this.render()));
    this.subs.push(subscribeToColumnRemoval(this, {
      latitudeColumnName: null,
      longitudeColumnName: null,
      magnitudeColumnName: () => this.numColumnNames()[0],
      colorByColumnName: () => this.numColumnNames()[0],
    }));
    this.subs.push(this.signals.debounce(ui.onSizeChanged(this.root), 50).subscribe((_) => {
      const width = this.root.parentElement!.clientWidth;
      const height = this.root.parentElement!.clientHeight;
      this.renderer!.setSize(width, height);
      this.camera!.aspect = width / height;
      this.camera!.updateProjectionMatrix();
    }));
    this.render();
  }

  // Override onSourceRowsChanged to re-render the globe automatically on row source updates
  onSourceRowsChanged() {
    this.render();
  }

  onPropertyChanged(property: DG.Property) {
    super.onPropertyChanged(property);
    if (this.initialized) {
      this.orbControls!.autoRotate = this.autorotation;
      this.render();
    }
  }

  detach() {
    this.signals.reset();
    if (this.animationFrameId !== undefined)
      cancelAnimationFrame(this.animationFrameId);
    this.orbControls?.dispose();
    this.renderer?.dispose();
    this.subs.forEach((sub) => sub.unsubscribe());
    super.detach();
  }

  getCoordinates() {
    if (!this.latitudeColumnName || !this.longitudeColumnName) {
      this.points = [];
      return;
    }
    this.points.length = 0;
    const latCol = this.dataFrame.col(this.latitudeColumnName);
    const lonCol = this.dataFrame.col(this.longitudeColumnName);
    const colorByCol = this.dataFrame.col(this.colorByColumnName);
    const magCol = this.dataFrame.col(this.magnitudeColumnName);
    if (!latCol || !lonCol || !colorByCol || !magCol)
      return;

    const lat = latCol.getRawData();
    const lon = lonCol.getRawData();

    const magRange = [magCol.min, magCol.max];
    const color = scaleSequential().interpolator(interpolateYlOrRd);
    if (this.magnitudeColumnName === this.colorByColumnName) color.domain(magRange);
    else color.domain([colorByCol.min, colorByCol.max]);

    const altRange = [0.1, this.rScale(this.pointAltitude)];
    if (altRange[1] < 0.1) altRange[0] = 0;
    const size = scaleSqrt(magRange, altRange);

    const magData = magCol.getRawData();
    const colorByColData = colorByCol.getRawData();
    for (const i of this.filter.getSelectedIndexes()) {
      this.points.push({
        lat: lat[i],
        lng: lon[i],
        size: size(magData[i]),
        color: color(colorByColData[i]),
      });
    }
  }

  static isNumerical(col: DG.Column): boolean {
    return ['double', 'int'].includes(col.type) && !col.isVirtual;
  }

  numColumnNames(): string[] {
    return this.dataFrame.columns.toList().filter((col) => GlobeViewer.isNumerical(col)).map((col) => col.name);
  }

  private columnTypeError(): string | null {
    const roles: [string, string][] = [['Latitude', this.latitudeColumnName], ['Longitude', this.longitudeColumnName],
      ['Magnitude', this.magnitudeColumnName], ['Color', this.colorByColumnName]];
    for (const [role, name] of roles) {
      const col = name ? this.dataFrame.col(name) : null;
      if (col && !GlobeViewer.isNumerical(col)) {
        const kind = col.isVirtual ? 'virtual' : `of type ${col.type}`;
        return `${role} column "${col.name}" is ${kind}: the Globe viewer requires an int or double column.`;
      }
    }
    return null;
  }

  _testColumns() {
    return this.numColumnNames().length >= 1;
  }

  render() {
    this.signals.render(() => this.draw());
  }

  private draw() {
    if (!this._testColumns()) {
      MessageHandler._showMessage(this.root, 'The Globe viewer requires a minimum of 1 numerical column.', ERROR_CLASS);
      return;
    }
    const typeError = this.columnTypeError();
    if (typeError !== null) {
      MessageHandler._showMessage(this.root, typeError, ERROR_CLASS);
      this.points = [];
      this.globe!.pointsData(this.points);
      return;
    }
    MessageHandler._removeMessage(this.root, ERROR_CLASS);

    this.getCoordinates();
    this.globe!
      .pointsData(this.points)
      .pointAltitude('size')
      .pointColor('color')
      .pointRadius(this.rScale(this.pointRadius));
  }
}
