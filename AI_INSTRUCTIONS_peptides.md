# AI Instructions — Peptides / Biologics (pyPept + Biopython)

Covers BILN/HELM/FASTA handling and the `dbiologic` models. See `applib/bio/biln.py` and `dbiologic/models.py::Monomer`.

## Stack

- **pyPept** (`git+https://github.com/Boehringer-Ingelheim/pyPept.git`) — BILN is the master notation; converts BILN ↔ HELM ↔ FASTA; builds RDKit molecules from sequences. Requires Biopython + RDKit (both installed).
- **Biopython** (`Bio.SeqIO`, `Bio.SeqUtils.ProtParam.ProteinAnalysis`) — FASTA parsing and protein properties.

## Conversion API (use these, don't re-implement)

`applib/bio/biln.py`:
- `biln_to_helm(biln)` / `helm_to_biln(helm)` — raise `ValueError` on invalid input.
- `fasta_to_biln(fasta)` — accepts with/without `>` header (Biopython `SeqIO`).
- `biln_to_fasta(biln)` — main chain only (branches after `.` ignored); raises `ValueError` for non-natural residues.
- `is_valid_biln(biln)` — `BILNParser.IsValidSequence`.
- `sync_sequences(biln, helm, fasta, changed)` — regenerate derived fields from the highest-priority edited field (BILN > HELM > FASTA); clears a derived field on conversion failure. Use in form/save logic, never hand-roll the sync.
- `biln_to_mol(biln)` — RDKit mol via `pyPept.sequence.Sequence` + `pyPept.molecule.Molecule`; monomer library read from the DB when available.
- `biln_molecular_weight(biln)` — average MW (Da) via `rdkit.Chem.Descriptors.MolWt`.
- `render_biln_svg` / `render_helm_svg` / `write_2d_svg` — RDKit `MolDraw2DSVG` 2D rendering.

## Monomer library (DB-backed)

- `dbiologic.models.Monomer` mirrors the pyPept monomer SDF:
  - `monomer_id` PK (`MON…`), `symbol` (unique) — the pyPept index key
  - `mol` = `MolField` (query/render), **`molfile` = TextField keeping the exact SDF block with R-group annotations** (round-trip fidelity)
  - `rgroups[]`, `rgroup_idx[]`, `attachment_idx[]` — parsed R-group/attachment metadata
- `Monomer.spec_from_database()` returns the pyPept-compatible DataFrame (indexed by `symbol`, `m_romol` + property columns); `biln_to_mol()` patches `pyPept.sequence.get_monomer_info` to read from this instead of the bundled SDF.
- Seed via `python manage.py import_pypept_monomers --path dbiologic/monomers/pyPept_Monomers.sdf`.
- **When editing a Monomer**: update `molfile` and let `save()` re-parse it into `mol` (`Monomer.set_molecule()` / `save()` already sync these). Keep `symbol` stable — it is the foreign key used by pyPept.

## Rules

1. **BILN is canonical.** Always validate with `is_valid_biln()` before persisting; sync derived fields via `sync_sequences(..., changed=...)`.
2. **Never import pyPept at module top-level** in widely imported modules — import lazily inside functions so the app still boots if pyPept is missing (pattern already used in `biln.py`).
3. **Branched/cyclic peptides**: BILN branches go after `.`; FASTA can only represent the linear main chain (20 natural AA). Modified/non-natural residues make FASTA conversion fail — handle that `ValueError` and clear FASTA.
4. **2D structure rendering** uses RDKit `MolDraw2DSVG` → SVG string; keep pyPept-specific drawing in `applib/bio/biln.py`, don't spread it across views.
5. `Biologic` stores the sequence (BILN/HELM/FASTA); `Biologic_Isoform` adds isoform-specific forms; `Isoform_Batch` links batches; `Biologic_Modification` links an isoform to `Modification_Dictionary` entries split by N/C-terminal position. Follow `AuditModel` conventions for all of them.
6. Protein property computations (mw, pI, instability…) go through `Bio.SeqUtils.ProtParam.ProteinAnalysis` where appropriate; use `biln_to_fasta()` to obtain the one-letter sequence first.
7. **Do not** parse BILN with regex in app code — always go through `BILNParser`/`Converter` (regex is only acceptable inside `biln.py` helpers).
