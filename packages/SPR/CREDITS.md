# SPR — Third-Party Software and Data

The `@datagrok/spr` package is distributed under the MIT license that covers
the rest of the `public/` repository (see
[`../../LICENSE.md`](../../LICENSE.md)). It builds on the software and data
below.

## 1. Software

### pyKinGenie

The kinetic models and fits in `src/crux/binding_wasm_bg.wasm` are a port to
Rust of pyKinGenie by Osvaldo Burastero.

- Upstream: https://github.com/osvalB/pykingenie
- License: **MIT**

```
MIT License

Copyright (c) [2025] [Osvaldo Burastero]

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

## 2. Demo data

### Biacore T200: `files/demo-data/biacore-t200/`

Example files of the *TitrationAnalysis* tool, Duke University.

- Source: https://github.com/DukeCHSI/TitrationAnalysis, folder "Example Files - T200"
- License: **CC BY 4.0**, https://creativecommons.org/licenses/by/4.0/
- Changes: the files are renamed, and the text file is converted from Latin-1
  to UTF-8. The data is unchanged.
- Cite: Li, Kan, & Dennison, S Moses. (2023). *TitrationAnalysis tool*
  (v1.0.0). Zenodo. https://doi.org/10.5281/zenodo.7998652
- Paper: Li K, Huntwork RHC, Horn GQ, Alam SM, Tomaras GD, Dennison SM.
  *TitrationAnalysis*: a tool for high throughput binding kinetics data
  analysis for multiple label-free platforms. Gates Open Res 2023, 7:107.
  https://doi.org/10.12688/gatesopenres.14743.2

### Biacore T200 Control result file: `files/demo-data/biacore-blr/`

One SPR run of Vummidi et al., a Biacore T200 `.blr` result file.

- Source: https://doi.org/10.5281/zenodo.5011513, file
  "SPR sensograms with Streptavidin_2.blr"
- License: **CC BY 4.0**, https://creativecommons.org/licenses/by/4.0/
- Changes: the file is renamed to `Streptavidin_Dsuprabodies.blr`. Its bytes are unchanged.
- Cite: Vummidi, B. R., Farrera-Soler, L., Daguer, J.-P., Dockerill, M., Barluenga, S., &
  Winssinger, N. (2021). *A mating mechanism to generate diversity for the Darwinian selection
  of DNA-encoded synthetic molecules* [Data set]. Zenodo.
  https://doi.org/10.5281/zenodo.5011513

The other folders of `files/demo-data/` hold synthetic data made for this
package.
