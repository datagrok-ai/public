# math changelog

## 1.3.3 (2026-12-30)

* WebGPU Hamming and Monomer chemical distance: Positions where both entries have a gap no longer count, neither as a match nor in the length, and a gap against a monomer is a full difference. Applies when the column's options name the gap character (`gapChar`); without it the distances are as before

## 1.3.2 (2026-12-09)

* multiColWebGPUKNN, multiColWebGPUSparseMatrix: The distance shaders read the two entries where they lie instead of copying both for every pair, and the bit-array distances (Tanimoto, Cosine, Sokal, Asymmetric) take each entry's set bits from `suppInfo.onBits<i>`, counted once (`ON_BITS_DISTANCES`), instead of counting both entries' bits for every pair. The same neighbors and pairs for every metric (Metal and SwiftShader); the KNN of 100K Morgan fingerprints 15.9 s → 1.9 s on an Apple M5 Pro (20K: 11.3 s → 5.8 s on SwiftShader), the sparse matrix of 30K 0.9 s → 0.3 s
* DBSCAN: A TypeScript implementation with a grid index (`dbscanClusters`) replaces the C++ (WebAssembly) one, which compared every point with all others in each region query; the same labels, its quirks included (`epsilon` bounds the squared distance, points of no cluster are -1). A 100K-molecule chemical space embedding: 7.7 s → 0.7 s
* Depends on `datagrok-api` `^1.28.1` again: 1.3.1 was published with `^1.28.2`, the js-api version in the repository that day (`workspace:^`), though it uses nothing added after 1.28.1

## 1.3.1 (2026-12-09)

* multiColWebGPUKNN: Sizes its GPU submissions by their measured time, about 100 ms each and never planned past 200 ms (`nextSubmitWork`, `TARGET_SUBMIT_MS` in `webGPU/submit-size.ts`; the new last argument `targetSubmitMs`), instead of a fixed 10,000 rows x 10,000 / complexity candidates (50 ms each on an Apple M5 Pro, 0.5-1 s on SwiftShader). On a laptop's integrated Intel GPU, Windows reset the GPU as hung during one of those (`DXGI_ERROR_DEVICE_HUNG`, Chemical space on 100K molecules), the KNN and the UMAP fit fell back to the CPU, and WebGPU stayed lost in the browser until it restarted. The first submission is a 64th of the old one, each next one follows the time of the last (down in proportion when over 100 ms, up to double when under); a chunk started with few rows (heavy metrics, while the submissions grow) starts over with more, since its rows run in parallel. The neighbors found are the same, and the time too (Apple M5 Pro, 100K fingerprints: 15-19 s either way). On SwiftShader (WebGPU on the CPU, a slow GPU) the slowest submission of Chemical space on 100K molecules took 185 ms, against 0.5-1 s before, and the fit stayed on the GPU. The pipeline is compiled and the data uploaded before the first submission is timed

## 1.3.0 (2026-11-27)

* WebGPU UMAP: `UmapParams.random` (default `Math.random`) seeds the fit, so a seeded generator gives the same coordinates on every run on the same GPU. It draws the initial embedding and one seed, from which every edge gets a random stream of its own in every epoch (a PCG hash of the seed, the epoch and the edge), in place of a buffer of per-edge numbers from `Math.random`. The fit no longer depends on the order the GPU runs its threads in: an epoch runs its edges in 8 interleaved steps, each reading the embeddings the step before left and adding its moves to them with integer atomics; before, threads read embeddings other threads were changing, and two runs never matched. Layouts keep as many nearest neighbors as the CPU ones (30K-row swiss roll: 0.70 of 15 kept, against 0.64 before and 0.70 on the CPU; 100K rows: 0.62, against 0.52 before) and take about as long on a discrete GPU, up to about 20% longer on an integrated one
* WebGPU UMAP: Fixed negative samples now and then reading past the last vertex: the sample index was computed in f32 and could round up to the vertex count

* getGPUDevice: `getGPURenderer` names the GPU the browser runs on (WebGL's unmasked renderer) and `isIntegratedGPU` tells whether that name is a GPU built into the CPU (Intel but Arc A/B cards, AMD Radeon "Graphics" without RX, Pro or Instinct)
* getGPUAdapterDescription: Describes the high-performance adapter getGPUDevice computes on; it requested a default adapter of its own, and when it ran first getGPUDevice computed on that one

## 1.2.10

* WebGPU: Every compute shader runs 8 x 8 = 64-invocation workgroups (`WORKGROUP_DIM`) instead of 10 x 10 = 100, a whole number of subgroups on any GPU: on Intel's Windows driver the last, partly filled subgroup of a 100-invocation workgroup (invocations 96-99) did not run once the same pipeline was created again in a page, so any kernel could lose those threads' work (MMP, generations, UMAP, KNN, sparse matrix, MCL)
* webGPUMMP: Fixed the second MMP analysis in a page finding no pairs and dispatching forever (the lost invocations above held the work of a small table); the dispatch loop now stops after the most passes the data can need and throws, so that the caller falls back to the CPU
* webGPUMMP: Fixed the last two molecules never being compared: the last thread's range ended at the last pair instead of past it

## 1.2.9

* getGPUDevice: Returns the device at once instead of waiting 10 ms on every call to see if it was lost; a lost device, and its adapter, are replaced on the next call

## 1.2.6 (2024-12-17)

* Vector distance functions support on webGPU

## 1.2.5 (2024-12-17)

* Generations updated

## 1.2.4 (2024-12-13)

* Remove deprecated adapter info function

## 1.2.3 (2024-10-17)

Fix compatibility with newer version of wgpu types

## 1.2.2 (2024-10-16)

* Increase complexity of bit array functions

## 1.2.1 (2024-09-25)

* Expect navigator.gpu to be undefined in some browsers

## 1.1.13 (2024-09-06)

Bump Api version

## 1.1.12 (2024-08-07)

Correct NW calculation on webGPU

## 1.1.11 (2024-08-06)

Modify MCL and NW calculations on webGPU

## 1.1.10 (2024-06-07)

MMP generations on webGPU

## 1.1.9 (2024-05-27)

Add inflation factor to MCL

## 1.1.8 (2024-05-16)

Fix inconsistent KNN size in webGPU.

## 1.1.7 (2024-05-09)

* Fix webGPU description nullish value.

## 1.1.6 (2024-04-25)

Matched molecular pairs analysis paralleled via gpu.

## 1.1.5 (2024-04-25)

Use npm for gpu rules storage.

## 1.1.4 (2024-04-25)

Add webGPU MCL implementation.

## 1.1.3 (2024-04-23)

Introduce rules for GPU usage

## 1.1.2 (2024-04-15)

Fix webGPU numeric distance with 0 range

## 1.1.1 (2024-04-14)

Add checks for webGPU distances.

## 1.1.0 (2024-04-14)

### Features

* Add webGPU Sparse matrix calculation.
* Add webGPU UMAP implementation.
* Restructure API to be more modular.

## 1.0.8 (2024-04-05)

Add webGPU KNN calculation.

## 1.0.2 (2023-07-21)

A new library intended to be used for high efficiency (mostly wasm) calculations.

*Dependency: datagarok-api >= 1.15.0*

### Features

Added wasm algorithm for hierarchical clustering, which is used by the [Dendrogram](https://github.com/datagrok-ai/public/tree/master/packages/Dendrogram) package.
