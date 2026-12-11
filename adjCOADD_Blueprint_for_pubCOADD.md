# adjCOADD → pubCOADD Blueprint

This document captures the architecture, conventions and reusable building blocks of the **adjCOADD** project so they can be transplanted into a new **public-facing project ("pubCOADD")** that focuses only on:

- `dsample.COADD_Compound` — the public compound registry
- `dscreen.assaydata_*` — assay/dose-response results linked to those compounds
- chemical structures (`dchem.Chem_Structure` + RDKit Mol/Bfp fields)

It documents what exists, how the pieces fit together, and what to keep vs. simplify.

---

## 1. High-level architecture

adjCOADD is a **Django 6 + PostgreSQL (multi-schema) + HTMX** application. It is a classic Django MVT layout with two deliberate architectural choices:

1. **One database connection per schema.** Each domain app lives in its own PostgreSQL schema (search path). A single physical database is addressed through multiple `DATABASES` entries, one per schema, and a `DatabaseRouter` routes each model by its `app_label`. Cross-schema foreign keys exist but cannot be SQL-JOINed — they are dereferenced in Python.
2. **Thin views, fat shared base classes.** All CRUD/list/detail/export views and all forms/filters descend from small shared bases in `applib/django/base` and `apputil`. Models descend from a single `AuditModel` that adds audit fields, soft-delete, ID sequences and display metadata.

```
adjcoadd/            project config (settings, urls, routers, constants)
apputil/             core cross-cutting app (user, audit base model, dictionary, menus, logging, shared views/templates/templatetags)
applib/              pure-Python libraries (django base classes, mol standardisation, bio, plate, process, report, external SQL)
applog/              log files only (django_server.log, user.log)
d*  (dsample, dscreen, dchem, dplate, dorganism, dcell, ddrug, dgene, dbiologic, dcollab, dsummary)
                     domain apps, one PostgreSQL schema each
frontend/            Ketcher build scaffold (Vite) → static/js/ketcher3
static/              js / css / images
templates/           project-wide shared templates (datatable, detailview, utils, modal, cardview, process, …)
utilities/           standalone scripts (migration, upload, reg_chem, summary, …)
tests/               unit + dev tests (not exhaustive)
zdoc/                setup/deployment docs + an `application_template` app skeleton
```

---

## 2. Folder structure (annotated)

| Path | Purpose |
|---|---|
| `adjcoadd/settings.py` | Single settings module with a `DEVELOPMENT` environment switch |
| `adjcoadd/urls.py` | Root URLconf; includes each app's `urls.py` under a prefix |
| `adjcoadd/routers.py` | `DatabaseRouter` mapping `app_label` → database alias |
| `adjcoadd/constants.py` | Shared constants: separators, URL templates, status lists, validators |
| `adjcoadd/asgi.py` / `wsgi.py` | ASGI/WSGI entry points |
| `apputil/models.py` | `ApplicationUser`, `AuditModel`, `Dictionary`, `ApplicationLog`, `Document`, `Menu`, `Menu_Item` |
| `apputil/views.py` | Auth, system info, and the CRUD views for apputil models (as reference implementations) |
| `apputil/context_processors.py` | `global_settings`, `navbar_menus` |
| `apputil/clear_session_middleware.py` | Custom middleware (session cleanup) |
| `apputil/templatetags/` | `custom_filters`, `pagination_url`, `settings_value` |
| `apputil/utils/` | `api_class`, `files_upload`, `form_wizard_tools`, `flex_pivottable`, `x_views_base`, `x_filters_base`, `x_users`, `cron`, `data_style`, `data_visual`, `validation_log` |
| `applib/django/base/` | `forms.py` (`Base_ModelForm`), `filters.py` (`Base_Filter`, `BaseStatus_Filter`), `views.py` (`Filtered_ListView`, CRUD/HTMX/export bases) |
| `applib/django/` | `foreignkey.py`, `restapi.py` |
| `applib/mol/` | `mol_standardize.py`, `smi.py`, `abase.py`, `inexport.py` — RDKit standardisation/registration |
| `applib/bio/` | dose-response, synergy, breakpoints, BILN |
| `applib/plate/`, `applib/process/`, `applib/report/`, `applib/project/`, `applib/collab/`, `applib/gene/` | domain logic libraries |
| `applib/data/` | `dfutils`, `set_fielddata`, `str_lists` |
| `applib/external/` | `sql_connector`, `sql_pgsql`, `sql_oracle`, `sql_mysql` |
| `dsample/models.py` | `Project`, `Library`, `Compound_Batch`, `COADD_Compound`, `ABase_Compound`, `ABase_Compound_Batch`, `Library_Compound` |
| `dsample/models_base.py` | `CmpBatchList_Base`, `Comb_CmpBatchList_Base` (abstract assay-data bases) |
| `dsample/views.py` | Project/ABase/COADD list + detail + report + structure-edit views |
| `dsample/forms.py` | `Project_Filter`, `ABase_Filter` (incl. generic structure search), `COADD_Filter`, Create/Update forms |
| `dsample/process_views.py` | wizard/process views for stockprep, submission, project info |
| `dscreen/models.py` | `Screen_Run`, `Assay`, `AssayData_MIC`, `AssayData_CC50`, `AssayData_HC50`, `AssayData_SynergyMIC`, `AssayData_SynergyIsobol` |
| `dscreen/views.py` | ScreenRun/Assay list/detail + `ScreenRun_ReportView` (modal + download) |
| `dchem/models.py` | `Chem_Structure` (registered structure + descriptors) |
| `dplate/models.py` | `MasterWell` (plate well with barcode, links to `cmpbatch_id`) |
| `templates/` | project-wide shared templates |
| `templates/datatable/` | list-page wrappers (`datatable_list_page.html`, `datatable_pag_action.html`, …) |
| `templates/detailview/` | `group_display.html`, `calculated_display.html`, `structure_group_view.html`, `audit_status.html` |
| `templates/utils/` | `sidebar.html`, `structure_search.html`, `structure_search_filter.html`, `molecule_structure*.html`, `ketcher.html`, `x_card.html`, upload/wizard helpers |
| `templates/modal/`, `templates/cardview/`, `templates/process/`, `templates/button/`, `templates/grid/`, `templates/icon/` | reusable UI fragments |

---

## 3. `settings.py` "split"

There is **no settings package** — a single `adjcoadd/settings.py` implements an environment split through a module-level flag:

```python
DEVELOPMENT = 'Test'   # None = Production; 'Work' | 'Local' | 'Meran' | 'Test' = dev variants
```

Everything environment-specific branches on `if DEVELOPMENT:` — `DEBUG`, `ALLOWED_HOSTS`, `MEDIA_ROOT`, `STORAGES`, DB host/credentials, backup filenames. Secrets are pulled from `os.environ` with a development fallback.

Key settings (the bits pubCOADD must reproduce or adapt):

```python
AUTH_USER_MODEL = 'apputil.ApplicationUser'
TIME_ZONE = 'Australia/Brisbane'
DJANGO_RDKIT_MOL_SERIALIZATION = "TEXT"          # MolField stored as SMILES text
DEFAULT_AUTO_FIELD = 'django.db.models.BigAutoField'
ROOT_URLCONF = 'adjcoadd.urls'
DATABASE_ROUTERS = ['adjcoadd.routers.DatabaseRouter']
```

`INSTALLED_APPS` includes: `django_rdkit`, `django_filters`, `crispy_forms`/`crispy_bootstrap5`, `dbbackup`, `sequences`, `rest_framework`(+`simplejwt`), `formtools`, `pgtrigger`, `django_crontab`, and all the app configs (`apputil.apps.ApputilConfig`, `dsample.apps.dSampleConfig`, …).

`TEMPLATES` adds a project-wide `BASE_DIR/'templates'` dir plus two context processors: `apputil.context_processors.global_settings` and `apputil.context_processors.navbar_menus`. Custom middleware: `apputil.clear_session_middleware.ClearSessionMiddleware`.

**Multi-schema databases.** `DATABASES` defines an alias per schema (e.g. `dsample`, `dscreen`, `dchem`, `dplate`, `apputil` via `default`), all pointing at the same physical PostgreSQL server but with a different `search_path`:

```python
DATABASES = {
    'default': {  # apputil/auth
        'OPTIONS': {'options': '-c search_path=apputil,dorganism,dcell,public', ...},
    },
    'dsample': {
        'OPTIONS': {'options': '-c search_path=dsample,dchem,dcollab,apputil,public', ...},
    },
    'dscreen': {
        'OPTIONS': {'options': '-c search_path=dscreen,dsample,dchem,dorganism,dcell,dplate,apputil,public', ...},
    },
    # …one alias per schema
}
```

`adjcoadd/routers.py::DatabaseRouter` maps each model's `app_label` to its alias, and allows relations only within the same route (so cross-schema FKs must be resolved manually).

> **For pubCOADD:** consider collapsing to a **single schema / single `default` database** — the only cross-schema link you actually need is `COADD_Compound → cmpbatch_id → dchem.Chem_Structure` and `assaydata → cmpbatch_id`, which all fit naturally in one schema. Keep `app_label = 'dsample'` conventions or rename freely.

---

## 4. App layout & naming conventions

- **`apputil`** is the *core* app: auth user, audit base model, dictionary, menus, logging, document handling, and all shared (non-`applib`) view/form/template/templatetag helpers. It owns the `default` schema.
- **`applib`** is a plain Python package (no models/migrations) of reusable libraries, organised by domain (`django/base`, `mol`, `bio`, `plate`, `process`, `report`, `data`, `external`, …).
- **`d*` apps** are domain apps. Convention:
  - `app_label` (in `Meta.app_label`) **equals the database alias/schema**, e.g. `app_label = 'dsample'`, `db_table = 'coadd_compound'`.
  - `apps.py` defines a simple `AppConfig` (e.g. `class dSampleConfig(AppConfig): name = 'dsample'`); `apputil.apps.ApputilConfig.ready()` imports `apputil.signals`.
  - `urls.py` exposes `name="<model>_list|_detail|_create|_update|_delete|_report"` under the root prefix (`/dsample/coadd/…`, `/dscreen/screenrun/…`).
  - Templates live under `templates/<app>/<model>/…` (e.g. `dsample/templates/dsample/coadd/coadd_detail.html`).
- DB tables use **lower_snake_case** (`coadd_compound`, `cmpbatch`, `chem_structure`, `app_user`, `app_dictionary`).

---

## 5. Custom user model

`apputil.models.ApplicationUser(AbstractUser)` — set via `AUTH_USER_MODEL`.

Notable design:

- **String PK**: `name` is the primary key (`"J.Zuegg"` style); `username` is the unique UQ login (`uqjzuegg`).
- Extra fields: `initials`, `organisation`, `department`, `group`, `phone`, `permission` (`Read`/`Write`/`Admin` string), `is_appuser`.
- `Meta.db_table = 'app_user'`.
- **Permission model** (`has_permission(level)`): a simple level ladder `Read=1 < Write=2 < Admin=10` — not Django groups/permissions.
- Helper classmethods: `get(user_name)`, `exists(...)`, `get_current_users()` (decodes live sessions from `django.contrib.sessions` to list logged-in users), `get_fields`/`get_modelfields` for list metadata.
- Auth backends: `django_auth_ldap.backend.LDAPBackend` (UQ AD) + `ModelBackend`.

> **For pubCOADD:** the *public* site should almost certainly drop LDAP and the `Read/Write/Admin` ladder in favour of plain Django auth or public read-only views (no login). Keep `ApplicationUser` only if you still need an admin/curation backend.

---

## 6. Core model: `AuditModel`

`apputil.models.AuditModel(models.Model)` (abstract) is the base of **every** domain model. It provides:

**Audit fields** (all `editable=False`):

- `astatus` (int, default 0, indexed) — soft delete/status flag. Constants: `REMOVED=-9`, `INVALID=-1`, `UNDEFINED=0`, `VALID=1`, `CONFIRMED=2`.
- `acreated_at`, `aupdated_at`, `adeleted_at` (timestamps).
- `acreated`, `aupdated`, `adeleted` — FKs to `ApplicationUser`.

**Audit-aware `save()`**: pops a `user=` kwarg and sets `acreated`/`acreated_at` on insert, `aupdated`/`aupdated_at` on update; optional `clean=True` triggers `full_clean()`. Views therefore always call `instance.save(user=request.user)`.

**Soft delete**: `remove(**kwargs)` sets `astatus=REMOVED` and stamps `adeleted`; `BaseStatus_Filter.qs` then filters `astatus__gte=0` so removed rows vanish from list views.

**Display metadata** (declared as class attributes):

```python
LIST_VIEW_FIELDS   = {'compound_id': 'ID', 'compound_name': 'Name', ...}
DETAIL_VIEW_GROUPS = [['compound_id','compound_code','compound_name', ...], [...], ...]
CALCULATED_FIELDS  = []            # fields excluded from create/update forms, shown read-only
CALC_VIEW_GROUPS   = []            # optional explicit grouping of calculated fields
CALC_VIEW_PER_ROW  = 16            # auto-chunk size when CALC_VIEW_GROUPS is empty
STATUS_VIEW_FIELDS = []
CARDS_FIELDS       = {}
DICTIONARY_FIELDS  = {'compound_type':'Compound_Type', ...}   # DB-backed choices
```

Methods:

- `get_fields(fields=None)` — resolve list-field names.
- `get_display_groups(group_defs=None)` — returns `[[{'label','value'}, …], …]` for `DETAIL_VIEW_GROUPS`; resolves labels via `verbose_name`, or a property getter's `short_description`/`verbose_name`, falling back to a humanised name.
- `get_calculated_display()` — same shape for calculated fields (groups from `CALC_VIEW_GROUPS` or auto-chunked).
- `_display_field_label(name)` — resolves a label for a field **or a `@property`** (this is how model properties appear in detail views).
- `next_id()` — builds `<ID_PREFIX><zero-padded sequence>` using `ID_SEQUENCE` (django-sequences) — e.g. `COADD_Compound`: `ID_PREFIX='C'`, `ID_PAD=9`, `ID_SEQUENCE='COADD_Compound'`.

**`Dictionary`** (`app_dictionary`): a generic DB-backed controlled-vocabulary table (`dict_value` PK, `dict_class`, `dict_app`, `dict_desc`, `dict_sort`). Models declare `DICTIONARY_FIELDS = {field_name: dict_class}` and the FK points at `Dictionary`; forms build choice lists with `Dictionary.get_filterobj(dict_class)` and `.get(...)` / `.exists(...)` helpers. **This replaces hard-coded `choices=` in most places.**

**`Menu` / `Menu_Item`** (`apputil`): DB-driven navigation. `navbar_menus` context processor builds a nested menu tree filtered by `permission` and `astatus`; items link via `url_name` (reversed) or `url_path`. A management command `apputil/management/commands/load_menu.py` seeds menus.

**`ApplicationLog`**: audit log rows (`ApplicationLog.add(LogCode, LogProc, LogType, user, object, desc, status)`), written by the base CRUD views.

---

## 7. Domain data model relevant to pubCOADD

### 7.1 `dsample.COADD_Compound` (`coadd_compound`)

The public compound record. Key field groups:

- **Identity**: `compound_id` (PK, `C` + 9 digits), `compound_code`, `compound_name`, `compound_desc`.
- **Provenance**: `project_id` (FK `Project`), `ora_compound_id`/`ora_project_id`/`ora_compound_type` (Oracle migration legacy).
- **Registration (curation level 1)**: `reg_smiles`, `reg_mw`, `reg_mf`, `reg_structure`, `reg_amount`(+unit), `reg_volume`(+unit), `reg_conc`(+unit), `reg_solvent`.
- **Standardisation (curation level 2)**: `std_status`, `std_process`, `std_issues`, `std_smiles`, `std_nfrag`, `std_salt`, `std_ion`, `std_solvent`, `std_metal`, `std_structure_type`, `std_mw`, `std_mf`, `std_smiles_extra`, `std_mw_extra`.
- **Structure & fingerprints (level 3)**: `smol` (`MolField`), `tfp2`/`ffp2`/`mfp2` (`BfpField`) — populated by a **pgtrigger** on insert/update:
  ```python
  New.mfp2 := morganbv_fp(NEW.smol);
  New.ffp2 := featmorganbv_fp(NEW.smol);
  New.tfp2 := torsionbv_fp(NEW.smol);
  ```
  Indexed with `GistIndex` on `smol`, `ffp2`, `mfp2`, `tfp2`.
- **External IDs**: `cpoz_sn`, `cpoz_id`, `coadd_id`, `chembl_id`, `spark_id`.
- **Publication**: `pub_status`, `pub_date`.

Properties / helpers: `structure_id` (returns `cmpbatch_id.structure_id.structure_id` with `short_description="Structure ID"`), `get()` / `exists()` classmethods, `save()` auto-creates the linked `Compound_Batch` when missing.

### 7.2 `dsample.Compound_Batch` (`cmpbatch`)

`cmpbatch_id` (PK, `CB` + 9), `batch_code`, `batch_source` (`CMPBATCH_SOURCES`), `salt_code`, `smiles_extra`, `mw_extra`, `full_mw`, `full_mf`, and crucially **`structure_id` → FK to `dchem.Chem_Structure`** (the final registered structure).

### 7.3 `dchem.Chem_Structure` (`chem_structure`)

The canonical registered structure:

- `structure_id` (PK, `CS` + 9), `structure_code`, `structure_name`, `structure_type` (Dictionary FK).
- `smol` (`MolField`), `tfp2`/`ffp2`/`mfp2` (`BfpField`).
- Computed **by pgtrigger** (single source of truth): `mfp2`/`ffp2`/`tfp2`, `inchikey`, `mw`, `mf`, `natoms`, `hba`, `hbd`, `logp`, `tpsa`, `fractioncsp3`, `nrotbonds`, `nrings`, `narorings`, `nhetarorings`, `nhetaliphrings` — all via `morganbv_fp`, `mol_inchikey`, `mol_amw`, `mol_formula`, `mol_numheavyatoms`, `mol_logp`, `mol_tpsa`, … SQL functions.

### 7.4 `dscreen` assay data

- `Screen_Run` (`screenrun`): screening run header (`run_id`, run type `PSR/HCR/QCR`, organism/cell, date, calculated `n_compounds`, `n_qc`, `n_structure` …).
- `Assay`: assay definition (name, readout, classes).
- Dose-response results: `AssayData_MIC`, `AssayData_CC50`, `AssayData_HC50` — each inherits `CmpBatchList_Base` (in `dsample/models_base.py`), which links results to compounds via:
  - `cmpbatch_lst` (Postgres `ArrayField`, ≤4 batch IDs),
  - `n_cmpbatches`,
  - `cmpbatch_id` (FK to `Compound_Batch`, used for single-compound rows).
- Combination/synergy results: `AssayData_SynergyMIC`, `AssayData_SynergyIsobol` — inherit `Comb_CmpBatchList_Base`.

> For pubCOADD, the public "compound → assay results" page is a simple join: `COADD_Compound.cmpbatch_id → assaydata.cmpbatch_lst/cmpbatch_id → Screen_Run/Assay` metadata. No `dplate`/`dorganism`/`dcell` are strictly required for read-only display.

---

## 8. Base-class library (`applib/django/base`)

### 8.1 Forms — `Base_ModelForm`

`applib/django/base/forms.py`:

- Adds `form-control`/`form-select` Bootstrap classes to every widget (except checkbox/radio/hidden).
- Auto-converts long `CharField`s (`max_length >= 200`) to multi-line `Textarea`.

All app Create/Update forms subclass it, then override `__init__` to set labels, Dictionary choices, and hide `CALCULATED_FIELDS`.

### 8.2 Filters — `Base_Filter` / `BaseStatus_Filter`

`applib/django/base/filters.py`:

- `Base_Filter(FilterSet)`: adds a `Search_all_fields` filter (cross-field `icontains` Q-object, with a `deep` variant for related tables), plus `filter_all_fields`/`filter_all_fields_deep` and a `multichoices_filter` (`overlap`) helper.
- `BaseStatus_Filter`: overrides `qs` to `astatus__gte=0` (hides soft-deleted rows).
- `TrigramFilter`: `icontains`-like trigram search (used for Organisation names).

Per-model filter classes (`Project_Filter`, `COADD_Filter`, `ABase_Filter` in `dsample/forms.py`) subclass `BaseStatus_Filter`, declare `CharFilter`/`ChoiceFilter`s, set Dictionary choices in `__init__`, and set labels from model `verbose_name`s.

### 8.3 Views

`applib/django/base/views.py` provides:

- `Filtered_ListView(ListView)` — the standard list view:
  - instantiates `filterset_class` from `request.GET`,
  - caches filtered PKs into the session (`<model>_cached_queryset`),
  - returns `.distinct()`, applies `order_by`,
  - exposes `filter` (filterset), `filterset` ("Selected: …" string), `fields`, `querycount`, `has_filters`, `paginate_by`.
  - `get_filter_record()` returns the non-excluded GET params (used for reset + the "Selected:" box).
- `Base_CreateView`, `Base_UpdateView`, `Base_RemoveView` — function-style generic CRUD (render form, `transaction.atomic(using=…)`, `form.save(commit=False)` then `instance.save(user=request.user)`, `ApplicationLog.add(...)`, redirect to `HTTP_REFERER`).
- `Htmx_UpdateView` — modal-friendly update view that handles `PUT` (htmx) and re-renders a row/modal fragment.
- `File_CreateView` — AJAX/file upload view.
- `Base_DataExportView` — export base (used for reports).

### 8.4 List-view subclasses (the pattern to copy)

`dsample.views.COAADD_ListView` and `ABase_ListView` show the canonical shape:

```python
class COADD_ListView(LoginRequiredMixin, Filtered_ListView):
    model = COADD_Compound
    template_name = 'dsample/coadd/coadd_list.html'
    filterset_class = COADD_Filter
    model_fields = model.LIST_VIEW_FIELDS
    model_name = 'COADD_Compound'
    app_name = 'dsample'
    paginate_by = 50
```

They add a **filter-first guard** (large tables are not evaluated until a filter is applied) and a custom `get_context_data` that skips the expensive full-table `COUNT()`.

---

## 9. View-layer conventions by feature

### Detail views (function-based)

`COADD_DetailView(req, pk)` pattern:

1. `get_object_or_404(Model, <pk_field>=pk)`.
2. Build read-only groups with `_object.get_display_groups()` (fed to `templates/detailview/group_display.html`).
3. Resolve the chemical structure with a documented priority — **(3)** registered molblock from `cmpbatch_id.structure_id.smol`, **(2)** `std_smiles`, **(1)** `reg_smiles` — and pass `structure_smiles` / `structure_molblock` / `structure_source` / `structure_format`.
4. Collect related sub-entities (e.g. storage `MasterWell`s) and pass as a sub-table.
5. `render(req, 'dsample/coadd/coadd_detail.html', context)`.

### Report views (modal → download link)

`Project_ReportView` / `ScreenRun_ReportView` share the pattern: a GET shows a **modal form** collecting report parameters; a POST renders the generated report (xlsx/pdf via `reportlab`) and returns a **download link**. See `dscreen/templates/dscreen/screenrun/screenrun_report_modal.html`.

### Structure editor

`COADD_StructureEditView` / `StructureConvertView` / `StructureCheckView` / `StructureSaveView` implement a Ketcher-based curation workflow (edit molfile → check → save) using `templates/utils/ketcher.html` and `dsample/templates/dsample/coadd/coadd_structure_edit.html`.

---

## 10. Template system

### 10.1 Shared templates (project-wide, `templates/`)

| Area | Files | Use |
|---|---|---|
| `datatable/` | `datatable_list_page.html`, `datatable_pag_action.html`, `datatable_pag.html`, subtable variants | list page shell + paginated row table |
| `detailview/` | `group_display.html`, `calculated_display.html`, `structure_group_view.html`, `audit_status.html` | read-only detail rendering driven by `get_display_groups()` / `get_calculated_display()` |
| `utils/` | `sidebar.html`, `structure_search.html`, `structure_search_filter.html` | filter sidebar + generic Ketcher structure search |
| `utils/` | `molecule_structure.html`, `molecule_structure_molblock.html` | RDKit.js SVG rendering (SMILES / molblock) |
| `utils/` | `ketcher.html`, `x_card.html`, `messagebox.html`, upload/wizard helpers | editor mount + shared widgets |
| `cardview/`, `modal/`, `process/`, `button/`, `grid/`, `icon/` | various | reusable UI fragments |

### 10.2 App templates

Convention: `templates/<app>/<model>/<model>_<action>.html`, e.g.:

```
dsample/templates/dsample/coadd/coadd_list.html
dsample/templates/dsample/coadd/coadd_detail.html
dsample/templates/dsample/coadd/coadd_display.html      # field-group detail fragment
dsample/templates/dsample/coadd/coadd_structure.html    # structure render panel
dsample/templates/dsample/coadd/coadd_structure_edit.html
```

List pages extend a datatable shell; detail pages include `group_display.html` + `calculated_display.html` + a structure panel.

### 10.3 Chemical structure rendering

- **RDKit.js (WASM)**: `molecule_structure.html` renders `<div class="molecule-structure-svg" data-smiles="…">` into SVG (client-side). `molecule_structure_molblock.html` does the same from a molblock.
- **Ketcher**: the bundled editor mounts at `<div id="root">`, reads `<input id="mol">`, and exposes `window.ketcher.getSmiles()/getMolfile('v2000')/getSmarts()/setMolecule()`. Mount is explicit via `window.initKetcher()`.

### 10.4 Generic structure search (reusable)

Recently built as a generic, model-agnostic feature:

- `templates/utils/structure_search.html` — full-screen Ketcher modal with **Exact / Substructure / Similarity** (threshold, default 0.9). Always reads SMILES via `getSmiles()`; the server aromatises and, for substructure, builds the query from a molblock (`qmol_from_ctab`).
- `templates/utils/structure_search_filter.html` — a "Structure" accordion item in the filter sidebar (readonly display + hidden `smiles` / `search_type` / `similarity` inputs + draw button).
- `templates/utils/sidebar.html` — includes the structure item when `context.structure_search` is truthy.
- Backend (see `dsample/forms.py::ABase_Filter.filter_structure`):
  - **exact** → `rmol__exact=canonical_smiles`
  - **substructure** → `rmol__hassubstruct=qmol_from_ctab_expr(molblock)` (plain Django `Func` emitting `qmol_from_ctab(cstring(%s))` — avoids both django-rdkit's `ConstructorFunc` param bug and RDKit's non-aromatic `qmol_from_smarts` issue)
  - **similarity** → `mfp2__tanimoto=MORGANBV_FP(Value(canonical_smiles))` with `config.tanimoto_threshold`

This is currently wired into `ABase_ListView`; the exact same pieces transfer to `COADD_ListView` (`smol`/`mfp2` are already on the model).

---

## 11. Frontend & static assets

- `static/css/`: `bootstrap_overrides.css`, `custom.css`, `table_wrap.css`, `ketcher2.css`.
- `static/js/`: jQuery 3.6.1, plus a large set of in-house helpers (`create_modal.js`, `loadModal.js`, `editablerow.js`, `editableTable.js`, `filter_toggle.js`, `plate_map.js`, `initialPivottable.js`, `childtable.js`, `search_organism*.js`, `load_indicator.js`, …).
- `static/js/ketcher3/`: the built Ketcher 3 bundle (`ketcher.bundle.js`, `style.css`, assets). Built from `frontend/ketcher` (Vite, package `ketcher-standalone`), output directly into the static tree. Templates load it as an ES module and call `window.initKetcher()` after the mount point exists.
- Structure rendering additionally uses the CDN `@rdkit/rdkit` WASM bundle in `molecule_structure.html`.

---

## 12. Structure standardisation & RDKit integration

- `applib/mol/mol_standardize.py` — the curation pipeline (uses RDKit `MolStandardize`, `molvs.Standardizer`, stereo enumeration, metal handling, salt/ion/solvent splitting, normalization transforms, alkoxide/metal patterns via SMARTS). Backs the `reg_smiles → std_smiles → registered Chem_Structure` workflow.
- `applib/mol/smi.py`, `abase.py`, `inexport.py` — SMILES helpers and ABase import.
- `utilities/reg_chem/01*.py … 04*.py` — standalone registration/standardisation scripts (stdchem/check/upd/reg/clean) that populate `std_*` fields and `Chem_Structure`.
- **django-rdkit** usage: `MolField` (`smol`), `BfpField` (`tfp2`/`ffp2`/`mfp2`), lookups `rmol__exact`, `rmol__hassubstruct`, `rmol__issubstruct`, `mfp2__tanimoto`; `MORGANBV_FP(...)`, `MOL_TO_SMILES` etc. Fingerprints/descriptors are computed **in the database** via `pgtrigger` (and Gist-indexed) rather than in Python.

---

## 13. Coding conventions (checklist)

1. **Every model subclasses `AuditModel`**; declare `LIST_VIEW_FIELDS`, `DETAIL_VIEW_GROUPS`, `CALCULATED_FIELDS`, `DICTIONARY_FIELDS`, `ID_SEQUENCE`/`ID_PREFIX`/`ID_PAD`.
2. **Primary keys are strings** built by `next_id()` (e.g. `compound_id`, `cmpbatch_id`, `structure_id`).
3. **Audit saving**: always `instance.save(user=request.user)`; delete via `instance.remove(user=…)`; filter via `BaseStatus_Filter` (`astatus__gte=0`).
4. **Numeric data** uses `DecimalField(max_digits=…, decimal_places=…)`, never float.
5. **Lists** use Postgres `ArrayField` (e.g. `cmpbatch_lst`) + `GinIndex`; overlap queries via `__overlap`.
6. **Choices** live in `Dictionary` (`DICTIONARY_FIELDS` → FK), populated via `Dictionary.get_filterobj(dict_class)`; fall back to `adjcoadd.constants` lists for rare fixed lists.
7. **Mol/Bfp columns** get `GistIndex`; computed mol-derived columns are set by `pgtrigger` SQL (not Python) so they stay in sync.
8. **Forms** subclass `Base_ModelForm`; **filters** subclass `BaseStatus_Filter`; **list views** subclass `Filtered_ListView`; **CRUD** uses `Base_CreateView`/`Base_UpdateView`/`Base_RemoveView` or `Htmx_UpdateView` for modals.
9. **Cross-schema FKs** (`cmpbatch_id`, `structure_id`, `MasterWell`) are dereferenced in Python (`.select_related` only within one schema); never SQL-JOIN across databases.
10. **URLs**: `name="<model>_list|_detail|_create|_update|_report"`; detail links use the `URL_LINKS` templates from `adjcoadd.constants`.
11. **Templates**: model-scoped folders; reuse `datatable/*`, `detailview/*`, `utils/*`; include `sidebar.html` for filter lists; keep display fragments (`<model>_display.html`) separate from full pages.
12. **Comments**: minimal; document *why* (especially the RDKit/pgtrigger/django-rdkit quirks), not what.

---

## 14. Dependencies & environment

Conda env: **`dj61py314`** — Python 3.14, Django 6.1.x. Key packages (from `requirements.txt`):

| Package | Version | Role |
|---|---|---|
| django | 6.1.x | framework |
| django-filter | 26.2 | list filtering |
| django-rdkit | 0.4.x | `MolField`/`BfpField` + RDKit SQL |
| rdkit / librdkit | 2026.09.x | cheminformatics (Python + cartridge) |
| django-pgtrigger | 4.17 | DB triggers for computed columns |
| django-sequences | 3.1 | ID sequences |
| django-crispy-forms / crispy-bootstrap5 | 2.7 / 2026.9 | form rendering |
| djangorestframework / simplejwt | 3.18 / 5.5 | API + JWT |
| django-auth-ldap / python-ldap | 5.4 / 3.4 | UQ AD auth |
| django-dbbackup / django-crontab | 5.3 / 0.7 | backups |
| django-model-utils | 5.0 | `Choices` |
| psycopg2 / postgresql | 2.9 / 18 | PostgreSQL driver/server |
| pandas / numpy / scipy / matplotlib / seaborn / statsmodels | — | data/reporting |
| reportlab / openpyxl / pdfplumber | — | report + import/export |
| molvs, biopython (via pyPept) | — | standardisation / peptides |

---

## 15. Recommended reuse plan for pubCOADD

**Keep (copy near-verbatim):**

- `apputil/models.py` — `AuditModel`, `ApplicationUser`, `Dictionary`, `Menu`/`Menu_Item`, `ApplicationLog`.
- `applib/django/base/` — `Base_ModelForm`, `Base_Filter`/`BaseStatus_Filter`, `Filtered_ListView`, CRUD/HTMX/export bases.
- `applib/mol/` + `utilities/reg_chem/` — standardisation pipeline.
- `dsample` models `COADD_Compound`, `Compound_Batch`, `models_base.CmpBatchList_Base`; `dchem.Chem_Structure`.
- `dsample` list/detail/report/structure-edit views + forms + templates.
- `dscreen` models for `Screen_Run`, `Assay`, `AssayData_*` and the report view (read-only side).
- Shared templates: `datatable/`, `detailview/`, `utils/` (sidebar, structure search, molecule rendering, ketcher).
- `frontend/ketcher/` build + `static/js/ketcher3/`.

**Simplify / drop for the public project:**

- **Single database/schema** — remove `DATABASE_ROUTERS` and the per-schema `DATABASES` aliases; keep one `default` database.
- **Drop LDAP** — use standard Django auth or public read-only pages.
- **Drop unused apps** — `dorganism`, `dcell`, `ddrug`, `dgene`, `dbiologic`, `dcollab`, `dplate`, `dsummary` unless needed (keep `dplate.MasterWell` only if storage locations are shown).
- **Settings** — replace the `DEVELOPMENT` inline branching with a proper `settings/` package (`base.py`, `dev.py`, `prod.py`) and `environ`-based secrets.
- **Hide curation internals** (`std_process`, `std_issues`, `ora_*`, `project_id`) on public pages; expose only `compound_id`, names, the rendered structure, and assay results.
- **Structure search** — wire the generic modal/sidebar into `COADD_ListView` (fields already exist: `smol`/`mfp2`); make it optional/public.

---

## 16. Key files quick-reference

| Concern | File |
|---|---|
| Settings / environment | `adjcoadd/settings.py` |
| DB router | `adjcoadd/routers.py` |
| Root URLs | `adjcoadd/urls.py` |
| Constants / URL templates | `adjcoadd/constants.py` |
| Custom user | `apputil/models.py` → `ApplicationUser` |
| Audit base model | `apputil/models.py` → `AuditModel` |
| Dictionary | `apputil/models.py` → `Dictionary` |
| Dynamic nav | `apputil/models.py` → `Menu`/`Menu_Item` + `apputil/context_processors.py` |
| Base form | `applib/django/base/forms.py` |
| Base filters | `applib/django/base/filters.py` |
| Base views | `applib/django/base/views.py` |
| Compound model | `dsample/models.py` → `COADD_Compound` |
| Batch model | `dsample/models.py` → `Compound_Batch` |
| Assay-data bases | `dsample/models_base.py` |
| Registered structure | `dchem/models.py` → `Chem_Structure` |
| Assay / screen models | `dscreen/models.py` |
| Compound list/detail | `dsample/views.py` → `COADD_ListView` / `COADD_DetailView` |
| Structure search filter | `dsample/forms.py` → `ABase_Filter.filter_structure` |
| Standardisation | `applib/mol/mol_standardize.py` |
| Ketcher build | `frontend/ketcher/` → `static/js/ketcher3/` |
| Structure rendering | `templates/utils/molecule_structure*.html` |
| Generic structure search | `templates/utils/structure_search*.html` |
