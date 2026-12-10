/** DBSCAN of 2D points, giving the labels the C++ (WebAssembly) implementation it replaces gave: `epsilon` bounds
 * the squared distance, clusters count from 1, points of no cluster are -1, and a new cluster's first region takes
 * the points in it from earlier clusters. That one compared every point with all others in each region query
 * (8 s for 100K points); this one compares it with the points of the 3 x 3 grid cells around it. */
export function dbscanClusters(x: Float32Array, y: Float32Array, epsilon: number, minPts: number): Int32Array {
  const n = x.length;
  const labels = new Int32Array(n).fill(-1);
  // the C++ took it as unsigned
  const minPoints = minPts >>> 0;
  const region = regionQuery(x, y, epsilon);
  let clusterId = 1;
  for (let p = 0; p < n; p++) {
    if (labels[p] !== -1)
      continue;
    const seeds = region(p);
    if (seeds.length < minPoints)
      continue;
    let core = 0;
    for (let k = 0; k < seeds.length; k++) {
      labels[seeds[k]] = clusterId;
      if (x[seeds[k]] === x[p] && y[seeds[k]] === y[p])
        core = k;
    }
    seeds.splice(core, 1);
    for (let k = 0; k < seeds.length; k++) {
      const neighbors = region(seeds[k]);
      if (neighbors.length < minPoints)
        continue;
      for (const r of neighbors) {
        if (labels[r] === -1) {
          seeds.push(r);
          labels[r] = clusterId;
        }
      }
    }
    clusterId++;
  }
  return labels;
}

/** The points within `epsilon` (squared distance, computed as the C++ did: float differences, double squares) of a
 * point. Their order changes no label: a cluster labels all it reaches, and only unlabeled points, before the next */
function regionQuery(x: Float32Array, y: Float32Array, epsilon: number): (p: number) => number[] {
  const n = x.length;
  const finite = (i: number) => Number.isFinite(x[i]) && Number.isFinite(y[i]);
  let minX = Infinity; let maxX = -Infinity; let minY = Infinity; let maxY = -Infinity;
  for (let i = 0; i < n; i++) {
    if (!finite(i))
      continue;
    minX = Math.min(minX, x[i]); maxX = Math.max(maxX, x[i]);
    minY = Math.min(minY, y[i]); maxY = Math.max(maxY, y[i]);
  }
  // a non-finite point is within epsilon of none, itself included; so is every point when epsilon is negative
  if (!(epsilon >= 0) || minX > maxX)
    return () => [];
  // a little wider than epsilon, so that rounding never puts a neighbor two cells away; at most 2^24 cells a side
  const maxCells = 1 << 24;
  const cell = Math.max(Math.sqrt(epsilon) * (1 + 1e-5), (maxX - minX) / maxCells, (maxY - minY) / maxCells,
    Number.MIN_VALUE);
  const cellsY = Math.floor((maxY - minY) / cell) + 1;
  const cellX = (i: number) => Math.floor((x[i] - minX) / cell);
  const cellY = (i: number) => Math.floor((y[i] - minY) / cell);

  // the points sorted by cell, in index order within one, and where each cell's points start and end
  const order: number[] = [];
  const keys = new Float64Array(n);
  for (let i = 0; i < n; i++) {
    if (finite(i)) {
      keys[i] = cellX(i) * cellsY + cellY(i);
      order.push(i);
    }
  }
  order.sort((a, b) => keys[a] - keys[b] || a - b);
  // the coordinates in that order, read one after another
  const sortedX = Float32Array.from(order, (i) => x[i]);
  const sortedY = Float32Array.from(order, (i) => y[i]);
  const cells = new Map<number, [number, number]>();
  for (let k = 0; k < order.length;) {
    const key = keys[order[k]];
    let end = k + 1;
    while (end < order.length && keys[order[end]] === key)
      end++;
    cells.set(key, [k, end]);
    k = end;
  }

  return (p: number) => {
    const found: number[] = [];
    if (!finite(p))
      return found;
    const px = x[p]; const py = y[p];
    const cx = cellX(p); const cy = cellY(p);
    for (let dx = -1; dx <= 1; dx++) {
      for (let dy = -1; dy <= 1; dy++) {
        if (cy + dy < 0 || cy + dy >= cellsY)
          continue;
        const range = cells.get((cx + dx) * cellsY + cy + dy);
        if (!range)
          continue;
        for (let k = range[0]; k < range[1]; k++) {
          const ddx = Math.fround(px - sortedX[k]);
          const ddy = Math.fround(py - sortedY[k]);
          if (ddx * ddx + ddy * ddy <= epsilon)
            found.push(order[k]);
        }
      }
    }
    return found;
  };
}

export async function dbscan(embedX: Float32Array, embedY: Float32Array, epsilon: number, minPts: number,
): Promise<Int32Array> {
  return dbscanClusters(embedX, embedY, epsilon, minPts);
}
