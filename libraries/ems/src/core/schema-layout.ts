/** Where the schema diagram draws its boxes and lines: referenced tables on the left, the tables that refer to them
 * on the right, lines only through the gaps between the columns of boxes. */

export interface LayoutTable {
  name: string;
  height: number;
  /** One line each: the target table and the y of the referencing row, from the top of the box. */
  refs: {to: string, y: number}[];
}

export interface LayoutEdge {
  from: string;
  to: string;
  path: string;
  /** Between neighbouring columns; a longer line crosses the columns between them. */
  near: boolean;
}

export interface SchemaLayout {
  boxes: Map<string, {x: number, y: number}>;
  edges: LayoutEdge[];
  width: number;
  height: number;
}

export interface LayoutOptions {
  boxWidth: number;
  /** The y of a line's end at its target, from the top of the box. */
  targetY: number;
}

interface Node {
  name?: string;
  layer: number;
  height: number;
  y: number;
  linked: Node[];
}

const MARGIN = 24;
const GAP = 20;
const GUTTER = 44;
const LANE = 7;
const SWEEPS = 8;
/** Tables without relations wrap at this many boxes, or at the diagram's width when it is wider. */
const LOOSE_COLUMNS = 4;

export function layoutSchema(tables: readonly LayoutTable[], {boxWidth, targetY}: LayoutOptions): SchemaLayout {
  const byName = new Map(tables.map((t) => [t.name, t]));
  const refs = tables.flatMap((t) => t.refs.filter((r) => r.to !== t.name && byName.has(r.to))
    .map((r) => ({from: t.name, ...r})));
  const related = new Set(refs.flatMap((r) => [r.from, r.to]));
  const depths = depthsOf(tables, byName);

  const layers: Node[][] = [];
  const add = (node: Node) => (layers[node.layer] ??= []).push(node);
  const nodes = new Map<string, Node>();
  for (const {name, height} of tables.filter((t) => related.has(t.name))) {
    const node: Node = {name, layer: depths.get(name)!, height, y: 0, linked: []};
    nodes.set(name, node);
    add(node);
  }
  for (let i = 0; i < layers.length; i++)
    layers[i] ??= [];
  // a line over several layers holds a place in each of them, so no box is put on its way
  const chains = refs.map((r) => {
    const from = nodes.get(r.from)!;
    const to = nodes.get(r.to)!;
    const step = Math.sign(to.layer - from.layer);
    const chain = [from];
    for (let layer = from.layer + step; step !== 0 && layer !== to.layer; layer += step) {
      const node: Node = {layer, height: 0, y: 0, linked: []};
      add(node);
      chain.push(node);
    }
    chain.push(to);
    for (let i = 1; i < chain.length; i++) {
      chain[i].linked.push(chain[i - 1]);
      chain[i - 1].linked.push(chain[i]);
    }
    return chain;
  });
  order(layers);

  const lanes: Node[][] = layers.map(() => []);
  const laneOf = (gutter: number, target: Node) => {
    const at = lanes[gutter].indexOf(target);
    return at < 0 ? lanes[gutter].push(target) - 1 : at;
  };
  for (const chain of chains) {
    for (let i = 1; i < chain.length; i++) {
      if (chain[i].layer !== chain[i - 1].layer)
        laneOf(Math.min(chain[i].layer, chain[i - 1].layer), chain[chain.length - 1]);
    }
  }
  const lefts: number[] = [];
  let width = MARGIN;
  layers.forEach((_, i) => {
    lefts.push(width);
    width += boxWidth + Math.max(GUTTER, (lanes[i].length + 2) * LANE);
  });
  let height = Math.max(0, ...layers.flat().map((n) => n.y + n.height)) + MARGIN;

  const boxes = new Map<string, {x: number, y: number}>();
  for (const [name, node] of nodes)
    boxes.set(name, {x: lefts[node.layer], y: node.y});
  const edges = refs.map((r, i) => {
    const chain = chains[i];
    const [from, to] = [chain[0], chain[chain.length - 1]];
    const end = to.y + targetY;
    const left = to.layer < from.layer;
    let path = `M${lefts[from.layer] + (to.layer > from.layer ? boxWidth : 0)} ${from.y + r.y}`;
    if (from.layer === to.layer)
      path += `h${-MARGIN / 2}V${end}h${MARGIN / 2}`;
    else {
      for (let k = 1; k < chain.length; k++) {
        const gutter = Math.min(chain[k].layer, chain[k - 1].layer);
        path += `H${lefts[gutter] + boxWidth + LANE * (laneOf(gutter, to) + 1)}V${chain[k] === to ? end : chain[k].y}`;
      }
      path += `H${lefts[to.layer] + (left ? boxWidth : 0)}`;
    }
    return {from: r.from, to: r.to, path, near: chain.length === 2 && from.layer !== to.layer};
  });

  const wrapAt = Math.max(width, MARGIN + LOOSE_COLUMNS * (boxWidth + GUTTER));
  let x = MARGIN;
  let row = 0;
  let y = nodes.size === 0 ? MARGIN : height;
  for (const {name, height: h} of tables.filter((t) => !related.has(t.name))) {
    if (x + boxWidth > wrapAt) {
      x = MARGIN;
      y += row + GAP;
      row = 0;
    }
    boxes.set(name, {x, y});
    row = Math.max(row, h);
    x += boxWidth + GUTTER;
    width = Math.max(width, x);
    height = y + row + MARGIN;
  }
  return {boxes, edges, width, height};
}

/** How many references lead from a table to one that refers to nothing, by the longest way; a circle is cut where
 * it closes. */
function depthsOf(tables: readonly LayoutTable[], byName: ReadonlyMap<string, LayoutTable>): Map<string, number> {
  const depths = new Map<string, number>();
  const open = new Set<string>();
  const visit = (t: LayoutTable): number => {
    const known = depths.get(t.name);
    if (known !== undefined || open.has(t.name))
      return known ?? -1;
    open.add(t.name);
    const depth = Math.max(0, ...t.refs.filter((r) => byName.has(r.to)).map((r) => visit(byName.get(r.to)!) + 1));
    depths.set(t.name, depth);
    return depth;
  };
  tables.forEach(visit);
  return depths;
}

/** Orders each layer by the middle of what its boxes are linked to, keeping the order with the fewest crossings. */
function order(layers: Node[][]): void {
  const place = () => {
    const heights = layers.map((l) => l.reduce((sum, n) => sum + n.height + GAP, -GAP));
    const tallest = Math.max(0, ...heights);
    layers.forEach((layer, i) => {
      let y = MARGIN + (tallest - heights[i]) / 2;
      for (const node of layer) {
        node.y = Math.round(y);
        y += node.height + GAP;
      }
    });
  };
  const middle = (n: Node) => n.y + n.height / 2;
  place();
  let best = layers.map((l) => [...l]);
  let fewest = crossings(layers);
  for (let sweep = 0; sweep < SWEEPS && fewest > 0; sweep++) {
    const indexes = [...layers.keys()];
    for (const i of sweep % 2 === 0 ? indexes : indexes.reverse()) {
      const at = new Map(layers[i].map((n) => [n, n.linked.length === 0 ? middle(n) :
        n.linked.reduce((sum, x) => sum + middle(x), 0) / n.linked.length]));
      layers[i].sort((a, b) => at.get(a)! - at.get(b)!);
      place();
    }
    const count = crossings(layers);
    if (count < fewest) {
      fewest = count;
      best = layers.map((l) => [...l]);
    }
  }
  best.forEach((l, i) => layers[i] = l);
  place();
}

function crossings(layers: Node[][]): number {
  let count = 0;
  for (const [i, layer] of layers.entries()) {
    const lines = layer.flatMap((a) => a.linked.filter((b) => b.layer === i + 1).map((b) => [a.y, b.y]));
    for (let a = 0; a < lines.length; a++) {
      for (let b = a + 1; b < lines.length; b++) {
        if ((lines[a][0] - lines[b][0]) * (lines[a][1] - lines[b][1]) < 0)
          count++;
      }
    }
  }
  return count;
}
