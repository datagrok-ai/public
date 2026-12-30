# Biacore T200 Control result file (`.blr`) — measured demo data

`Streptavidin_Dsuprabodies.blr` is a real Biacore T200 run, unchanged except for its name
(`SPR sensograms with Streptavidin_2.blr` upstream). See `../../../CREDITS.md` for the source,
the licence (CC BY 4.0) and the citation.

Unlike an X100 export, a `.blr` carries the analyte and its concentration per cycle, so no layout
workbook is needed: the package reads them from each cycle's keywords and the file's `ConcUnit`.

## The run

18 cycles on a CM5 chip, flow cells 3 and 4 with their subtracted pair `4-3`, 0.1 s sampling,
a 120 s injection about 63 s into each cycle and a regeneration at about 495 s.

| Analyte | Cycles | Concentrations |
|---|---|---|
| (startup) | 1–2 | buffer |
| Ala6 Hp | 3–10 | 0 (blank), 0.94-15 µM |
| ST-HP | 11–18 | 0 (blank), 1.9-30 µM |

Ala6 Hp is the study's alanine control and binds nothing, so its fit reads `no_binding`; ST-HP
binds its streptavidin with a KD of about 3 µM, inside the range the run injected. Responses
are small (Rmax about 5 RU): these are 3 kDa peptides.

The concentrations are **micromolar**: the file states `ConcUnit=µM` in its `FileTag` stream.
Benchling's allotropy (and so Crux, which reads `.blr` through it) labels the same numbers
nanomolar — it never reads `ConcUnit`. Biacore's own evaluation XML pairs `ConcUnit` with a
`MolarConcentration` that follows it, which is what the parser does.
