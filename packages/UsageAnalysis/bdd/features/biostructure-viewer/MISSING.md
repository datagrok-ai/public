# Biostructure viewer features — what is missing

## Still open

- The camera of the Mol* engine has no reading (`molstar-status.ts`): `biostructure-viewer` claims only that Reset
  Camera leaves the structure loaded. Claim when a reading exists: the camera moved by a drag, and back after Reset
  Camera.

## Won't do

- A double-click on an mmCIF and on a PDBQT, each a scenario of its own (2026-12-13): the double-click that opens a
  file's own view is claimed on a PDB (`file-open-and-preview`), and both formats load in Mol* in the preview
  scenario of the same feature.
