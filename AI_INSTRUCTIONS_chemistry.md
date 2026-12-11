# AI Instructions — Chemistry (RDKit / django-rdkit / Ketcher)

Covers `dchem`, `dsample` structure fields, RDKit integration, and the Ketcher editor. See `CONTEXT.md` §3/§4.

## Model-level rules (RDKit columns)

1. **`MolField` = `smol`**; **`BfpField` = `tfp2`/`ffp2`/`mfp2`**. Import from `django_rdkit.models`.
2. **All derived chemistry columns are computed in PostgreSQL, never Python.** Use a `pgtrigger.Trigger` (`operation=Insert|Update`, `when=Before`) calling RDKit cartridge SQL functions — copy `dchem/models.py::Chem_Structure.Meta.triggers`:
   - `morganbv_fp(NEW.smol)` → mfp2, `featmorganbv_fp` → ffp2, `torsionbv_fp` → tfp2
   - `mol_inchikey`, `mol_amw`, `mol_formula`, `mol_numheavyatoms`, `mol_logp`, `mol_tpsa`, `mol_numrotatablebonds`, `mol_fractioncsp3`, `mol_hba`, `mol_hbd`, `mol_numrings`, `mol_numaromaticrings`, `mol_numaromaticheterocycles`, `mol_numaliphaticheterocycles`
   - These fields are `editable=False` plain Django fields; the trigger is the single source of truth.
3. **Indexes**: `GistIndex` on `smol`, `ffp2`, `mfp2`, `tfp2`; regular `Index` on `inchikey`, `mf`, `mw`, `natoms`.
4. `DJANGO_RDKIT_MOL_SERIALIZATION = "TEXT"` (settings) — `MolField` is stored as SMILES text in the DB.
5. `COADD_Compound` (dsample) mirrors this: `smol` + `tfp2/ffp2/mfp2` populated by pgtrigger; curation levels: `reg_*` (raw) → `std_*` (standardised) → `smol`/fps (registered, linked via `Compound_Batch.structure_id`).

## Query rules (django-rdkit lookups)

- Exact: `filter(smol__exact=canonical_smiles)` (also `rmol__exact` alias seen in code).
- Substructure: `filter(smol__hassubstruct=qmol_from_ctab_expr(molblock))` — build the query mol from a **molblock**, not SMARTS/SMILES (avoids RDKit non-aromatic `qmol_from_smarts` issues).
- Superstructure: `smol__issubstruct=…`.
- Similarity: `annotate(similarity=TANIMOTO_SMILES('smol', smiles)).filter(similarity__gte=threshold)` or `mfp2__tanimoto=MORGANBV_FP(Value(smiles))` with `config.tanimoto_threshold`.
- Import helpers from `django_rdkit.models`: `MOL_FROM_SMILES`, `TANIMOTO_SMILES`, `MORGANBV_FP`, `MOL_TO_SMILES`.
- **Canonicalise** the input SMILES before exact search (standardise first — see below).

## Standardisation / registration

- Pipeline lives in `applib/mol/mol_standardize.py` (RDKit `MolStandardize`, `molvs.Standardizer`, stereo enumeration, salt/ion/solvent splitting, metal/alkoxide SMARTS handling).
- Standalone scripts: `utilities/reg_chem/` (stdchem/check/upd/reg/clean) populate `std_*` fields and `Chem_Structure`.
- `dsample` command `reg_compounds` drives registration. Always re-run standardisation after changing any `reg_smiles`.
- Structure resolution priority (use in detail views): **(3)** registered `cmpbatch_id.structure_id.smol` → **(2)** `std_smiles` → **(1)** `reg_smiles`.

## Ketcher editor

- Source: `frontend/ketcher/` (Vite, `ketcher-react` + `ketcher-standalone` **3.18.0**, self-contained — no struct-service URL). Build output: `static/js/ketcher3/ketcher.bundle.js`.
- Mount contract (see `frontend/ketcher/src/main.jsx`):
  - hidden `<input id="mol">` = initial molfile; `<div id="root">` = mount point
  - explicit mount via `window.initKetcher()`; page writes current molfile to `<input id="id_smol">` on "Update Smiles"
  - `window.ketcher.getSmiles()`, `getMolfile('v2000')`, `getSmarts()`, `setMolecule(str)`
- Django templates include `{% include 'utils/ketcher.html' %}` (loads the ES-module bundle + CSS) and call `window.initKetcher()` after the modal DOM exists.
- **After editing `frontend/ketcher/`**: `cd frontend/ketcher && npm run build` — do not edit `static/js/ketcher3/` directly.

## Generic structure search (reusable)

- Full-screen modal: `templates/utils/structure_search.html` (Exact / Substructure / Similarity; threshold default 0.9; always reads `getSmiles()`).
- Filter-sidebar item: `templates/utils/structure_search_filter.html` + hidden `smiles`/`search_type`/`similarity` inputs; included from `sidebar.html` when `context.structure_search` is truthy.
- Backend handler: `dsample/forms.py::ABase_Filter.filter_structure` — copy for new models (fields `smol`/`mfp2` must exist).

## Dos and don'ts

- Do: compute fingerprints/descriptors via pgtrigger; store canonical SMILES; Gist-index Mol/Bfp columns.
- Don't: compute descriptors in Python `save()`; store non-canonical SMILES in `smol`; build substructure queries from SMARTS; edit the built Ketcher bundle by hand.
