# adjCOADD — Project Context (for AI coding assistants)

CO-ADD micro-organism & antimicrobial drug-discovery database. Django 6 MVT app.
See also: `AI_DOCS_README.md` (file layout/maintenance), `AI_INSTRUCTIONS_*.md` (domain rules).

## 1. Tech Stack & Exact Versions

Env: conda **`dj61py314`** (conda-forge). Source of truth: `requirements.txt` (conda env export).

- Python 3.14.8 · Django 6.1.2
- DRF 3.18.3 · djangorestframework-simplejwt 5.5.1 · pyjwt 2.15.1
- django-rdkit 0.4.0 · rdkit/librdkit 2026.09.1 (Python + PostgreSQL RDKit cartridge)
- django-filter 26.2 · django-crispy-forms 2.7 · crispy-bootstrap5 2026.9
- django-pgtrigger 4.17.0 · django-sequences 3.1 · django-model-utils 5.0.0
- django-auth-ldap 5.4.0 · python-ldap 3.4.7
- django-dbbackup 5.3.1 · django-crontab 0.7.1 · django-formtools 2.7 · django-countries 9.1.0
- django-pandas 0.6.6 · django-tasks-db 0.13.0 (background task worker)
- psycopg2 2.9.12 · PostgreSQL 18.6
- pandas 3.0.6 · numpy 2.5.4 · scipy 1.18.1 · matplotlib 3.11.2 · seaborn 0.13.2 · statsmodels 0.15.0
- openpyxl 3.1.5 · reportlab 5.0.1 · pdfplumber 0.11.10 · cairosvg 2.9.1
- gunicorn 26.2.0 · clamd 1.0.2 · sqlalchemy 2.1.6 · oracledb 26.0.1 (legacy import)
- **pyPept** (pip, `git+https://github.com/Boehringer-Ingelheim/pyPept.git`) + **biopython** — BILN/HELM/FASTA peptides
- Frontend: **Ketcher 3.18.0** (`ketcher-react` + `ketcher-standalone`), React 18.3.1, Vite 5.4 (self-contained, no CDN)

## 2. Directory Tree

```
adjCOADD/
├── adjcoadd/                 # project config (single settings module)
│   ├── settings.py           #   DEVELOPMENT switch, multi-DB, LDAP, JWT, DRF
│   ├── urls.py               #   root URLconf (includes each app)
│   ├── routers.py            #   DatabaseRouter: app_label → DB alias
│   ├── constants.py          #   separators, URL_LINKS, status lists, validators
│   └── asgi.py / wsgi.py
├── apputil/                  # CORE app (default schema): auth, audit, dict, menus, log
│   ├── models.py             #   ApplicationUser, AuditModel, Dictionary, ApplicationLog, Document, Menu, Menu_Item
│   ├── views.py / urls.py / forms.py / admin.py / signals.py / apps.py
│   ├── context_processors.py #   global_settings, navbar_menus
│   ├── clear_session_middleware.py
│   ├── utils/                #   api_class, x_views_base, x_filters_base, files_upload, form_wizard_tools, cron…
│   ├── templatetags/         #   custom_filters, pagination_url, settings_value
│   ├── management/commands/  #   load_menu
│   ├── migrations/           #   6 migrations (app_user, app_dictionary, menus…)
│   └── templates/
├── applib/                   # pure-Python libraries (NO models/migrations)
│   ├── django/base/          #   forms.py (Base_ModelForm), filters.py (Base_Filter), views.py (CRUD/list/export bases)
│   ├── django/               #   foreignkey.py, restapi.py (IsAppUser)
│   ├── mol/                  #   mol_standardize.py, smi.py, abase.py, reg_coadd_compounds.py
│   ├── bio/                  #   doseresponse.py, synergy.py, breakpoints.py, biln.py (pyPept), bio_data.py
│   ├── plate/ process/ report/ project/ collab/ gene/ data/ external/
├── dorganism/                # organisms: Taxonomy, Organism, Organism_Batch, OrgBatch_Stock, Organism_Culture
├── dcell/                    # cells: Cell, Cell_Batch, CellBatch_Stock, Cell_Culture
├── dbiologic/                # biologics/peptides: Biologic, Biologic_Isoform, Isoform_Batch, Monomer, Modification_Dictionary
├── ddrug/                    # drugs: Drug, Breakpoint, VITEK_Card/AST/ID, MIC_COADD, MIC_Pub (+ JWT token views)
├── dgene/                    # genomics: Genome_Sequence, ID_Pub, ID_Sequence, WGS_FastQC, WGS_CheckM, Gene, AMR_Genotype
├── dchem/                    # chemistry: Chem_Structure, Chem_Salt, Chem_Group, Chem_Reaction, AminoAcid, Chem_Conformer
├── dcollab/                  # collaborators: Organisation, Collab_User, Collab_Group, Collab_Membership, Data_Source
├── dsample/                  # samples/compounds: Project, Library, Compound_Batch, COADD_Compound, ABase_Compound, Library_Compound
│   ├── models_base.py        #   CmpBatchList_Base, Sample_Base, Comb_CmpBatchList_Base (abstract assay-data bases)
│   └── process_views.py / tasks.py
├── dplate/                   # plates: Labware, Plate, TestPlate/TestWell, MasterPlate/MasterWell
├── dscreen/                  # screening: Screen_Run, Assay, AssayData_MIC/CC50/HC50, AssayData_SynergyMIC/Isobol
├── dsummary/                 # summary/aggregate models (Summary_CmpBatch*, Summary_Structure*)
├── frontend/ketcher/         # Vite build → static/js/ketcher3/ (ketcher.bundle.js)
├── static/                   # css/, js/ (ketcher3, jQuery, in-house helpers), images/
├── templates/                # shared: datatable/, detailview/, utils/ (ketcher.html, structure_search.html), modal/, cardview/
├── tests/                    # unit_tests/, dev_tests/ (not exhaustive)
├── utilities/                # reset_migration.sh, run_testserver.sh, reg_chem/, summary_data/, ora_migrate/
├── zdoc/                     # setup/deploy docs + application_template/ (app skeleton)
├── manage.py
├── requirements.txt          # conda env export (authoritative deps)
├── environment.yml / environment_prod.yml
├── setup.py / setup.cfg / MANIFEST.in / README.rst
└── adjCOADD_Blueprint_for_pubCOADD.md   # detailed architecture doc
```

## 3. Architectural Patterns & Coding Conventions

- **Classic Django MVT**, server-rendered templates + HTMX modals + jQuery datatables. No SPA (except Ketcher editor).
- **One physical PostgreSQL DB, many schemas.** Each domain app has its own schema + `DATABASES` alias; `adjcoadd/routers.py::DatabaseRouter` routes by `Meta.app_label`. Migrations run **per schema**: `manage.py migrate <app> --database <app>`. Cross-schema FKs (e.g. `Compound_Batch → Chem_Structure`) exist but are dereferenced in Python — never SQL-joined across aliases.
- **Every domain model subclasses `apputil.models.AuditModel`** (abstract). Provides `astatus` soft-delete, `acreated/aupdated/adeleted` audit fields, `save(user=…)`, `remove()`, `next_id()` (django-sequences → `<ID_PREFIX><zero-pad>` string PK), `get()`/`exists()` classmethods, and display metadata class attrs (`LIST_VIEW_FIELDS`, `DETAIL_VIEW_GROUPS`, `CALCULATED_FIELDS`, `DICTIONARY_FIELDS`, `CARDS_FIELDS`).
- **String primary keys** (e.g. `compound_id` = `C000000001`, `structure_id` = `CS000000001`), generated by `next_id()` or a class-specific `find_Next_*ID()`.
- **Thin views, fat shared bases.** `applib/django/base/views.py` supplies `Filtered_ListView`, `Base_CreateView/UpdateView/RemoveView`, `Htmx_UpdateView`, `Base_DataExportView`. Each app declares a `*_VIEWS` config dict (`model`/`filter`/`create_form`/`update_form`/`pk`/`title`/templates) and small subclasses read from it (see `dchem/views.py`).
- **Forms/filters**: all ModelForms subclass `Base_ModelForm` (Bootstrap styling, auto-textarea); all FilterSets subclass `Base_Filter`/`BaseStatus_Filter` (adds `Search_all_fields`, hides `astatus < 0`).
- **Choices are DB-driven**: `Dictionary` table (`dict_class`/`dict_value`) replaces hard-coded `choices=`. Models declare `DICTIONARY_FIELDS = {field: dict_class}`; forms use `Dictionary.get_filterobj()`.
- **Computed chemistry columns** (fingerprints, inchikey, mw, mf, logp…) are set by a `pgtrigger` **BEFORE INSERT/UPDATE SQL trigger**, not Python (single source of truth).
- **Numeric data**: always `DecimalField(max_digits=…, decimal_places=…)`; concentrations `(12,4)`. Never `float`.
- **Lists**: Postgres `ArrayField` + `GinIndex`; multi-compound links use `cmpbatch_lst` array + `n_cmpbatches` + single `cmpbatch_id` FK (see `CmpBatchList_Base`).
- **Auth**: custom `AUTH_USER_MODEL = apputil.ApplicationUser`; LDAP (UQ AD) + ModelBackend; permission ladder `Read=1 < Write=2 < Admin=10` via `has_permission()`; sessions expire at browser close.
- **APIs**: DRF `ModelViewSet`/`ListAPIView` under each app; JWT via simplejwt (token endpoint `/ddrug/api/token/`); permission `IsAppUser` (`applib/django/restapi.py`); base list view `apputil/utils/api_class.py::API_ListView`.
- **Background tasks**: Django 6 `django.tasks` with `django-tasks-db` DatabaseBackend (falls back to Immediate if not installed).
- **Environment split**: single `settings.py` with `DEVELOPMENT = None|'Test'|'Work'|'Local'|'Meran'` flag (no settings package).
- **Templates**: `templates/<app>/<model>/<model>_<action>.html`; shared fragments in `templates/{datatable,detailview,utils,modal,cardview}/`. Detail pages render `get_display_groups()` via `detailview/group_display.html`.
- **URLs**: `name="<model>_list|_detail|_create|_update|_delete|_report"`; cross-model links via `URL_LINKS` templates in `adjcoadd/constants.py`.
- **Comments**: minimal; only document *why* (especially RDKit/pgtrigger/django-rdkit quirks).

## 4. Core Data Models

Legend: `< AuditModel` = inherits soft-delete + audit + ID machinery. String PKs shown after `↗`.

```python
# ── apputil (core) ─────────────────────────────────────────────
class ApplicationUser(AbstractUser):            # AUTH_USER_MODEL, db_table 'app_user'
    name = CharField(primary_key=True)          # "J.Zuegg"
    username = CharField(unique=True)           # "uqjzuegg" (UQ login)
    initials, organisation, department, group, phone
    permission = CharField()                    # 'Read'|'Write'|'Admin'
    is_appuser = BooleanField()

class AuditModel(models.Model, abstract):
    astatus = IntegerField()                    # -9 REMOVED, -1 INVALID, 0 UNDEF, 1 VALID, 2 CONFIRMED
    acreated_at/aupdated_at/adeleted_at = DateTimeField()
    acreated/aupdated/adeleted → FK(ApplicationUser)
    # class attrs: LIST_VIEW_FIELDS, DETAIL_VIEW_GROUPS, CALCULATED_FIELDS,
    #              DICTIONARY_FIELDS, ID_SEQUENCE, ID_PREFIX, ID_PAD

class Dictionary < AuditModel:                  # 'app_dictionary'
    dict_value = CharField(primary_key=True)
    dict_class, dict_app, dict_desc, dict_sort

class ApplicationLog(models.Model):             # 'app_log' — ApplicationLog.add(...)
    log_code, log_proc, log_type, log_time, log_status, log_object, log_desc
    log_user → FK(ApplicationUser)

class Document < AuditModel:                    # doc_id PK, file uploads
class Menu < AuditModel:                        # menu_id PK
class Menu_Item < AuditModel:                   # item_id PK; menu_id → FK(Menu); parent → FK(self)

# ── dorganism ──────────────────────────────────────────────────
class Taxonomy < AuditModel:                    # organism_name PK; tax_id, org_class → FK(Dictionary)
class Organism < AuditModel:                    # organism_id PK ("GN_0001"); organism_name → FK(Taxonomy)
    # strain_ids, pub_id, strain_type[], strain_panel[], res_property, gen_property, source,
    # tax_id, mta_status→Dict, risk_group→Dict, biologist→FK(ApplicationUser), assoc_documents M2M
class Organism_Batch < AuditModel:              # batch_id PK; organism_id → FK(Organism)
class OrgBatch_Stock < AuditModel:              # orgbatch_id → FK(Organism_Batch); stock_type → Dict
class Organism_Culture < AuditModel:            # organism_id → FK(Organism); culture_type → Dict

# ── dcell ──────────────────────────────────────────────────────
class Cell < AuditModel:                        # cell_id PK ("CL_0001"); organism_name → FK(Taxonomy)
class Cell_Batch < AuditModel:                  # cellbatch_id PK; cell_id → FK(Cell)
class CellBatch_Stock < AuditModel:             # cellbatch_id → FK(Cell_Batch); stock_type → Dict
class Cell_Culture < AuditModel:                # cell_id → FK(Cell); culture_source → Dict

# ── ddrug ──────────────────────────────────────────────────────
class Drug < AuditModel:                        # drug_id PK; drug_name(unique), drug_type→Dict, drug_class/drug_target/antimicro (Char), max_phase, smiles, mw, mf, structure_ids[]
class Breakpoint < AuditModel:                  # drug_id → FK(Drug); bp_type, bp_value
class VITEK_Card < AuditModel:                  # card_barcode PK; card_type → Dict
class VITEK_AST < AuditModel:                   # drug_id → FK(Drug); card_barcode → FK(VITEK_Card)
class VITEK_ID < AuditModel:                    # card_barcode → FK(VITEK_Card)
class MIC_COADD < AuditModel:                   # drug_id → FK(Drug); organism_id → FK(Organism); run_id → FK(Screen_Run)
class MIC_Pub < AuditModel:                     # drug_id → FK(Drug); organism_id → FK(Organism); mic_type → Dict

# ── dchem (chemistry) ──────────────────────────────────────────
class Chem_Structure < AuditModel:              # structure_id PK ("CS…")
    smol = MolField(); tfp2/ffp2/mfp2 = BfpField()
    # inchikey, mf, mw, natoms, hba, hbd, logp, tpsa, fractioncsp3, nrotbonds,
    # nrings, narorings, nhetarorings, nhetaliphrings → set by pgtrigger
    structure_type → FK(Dictionary); parent_structure_ids[], atom_classes[]
class Chem_Salt < AuditModel:                   # salt_id PK; salt_type → Dict
class Chem_Group < AuditModel:                  # chemgroup_id PK; chemgroup_type → Dict
class Chem_Reaction < AuditModel:               # reaction_id PK; reaction_type → Dict
class AminoAcid < AuditModel:                   # aa_id PK; aa_code, aa_letter, smiles, mf, mw, link_* (C/N-term, ester, disulphide)
class Chem_Conformer < AuditModel:              # structure_id → FK(Chem_Structure); molblock_3d, raw_input, energy, is_default

# ── dbiologic (peptides/biologics) ─────────────────────────────
class Biologic < AuditModel:                    # biologic_id PK ("NB_…","MAB_…","PROT_…"); biln/helm/fasta (Text), mw, nseq, isoelectric_point, gravy, charge_at_ph7
class Biologic_Isoform < AuditModel:            # isoform_id PK; biologic_id → FK(Biologic)
class Isoform_Batch < AuditModel:               # isoform_id → FK(Biologic_Isoform)
class Modification_Dictionary < AuditModel:     # controlled vocabulary for modifications
class Biologic_Modification(models.Model):      # link: isoform ↔ Modification_Dictionary (+ N/C-terminal position)
class Monomer < AuditModel:                     # monomer_id PK ("MON…"); symbol (unique)
    mol = MolField(); molfile = TextField()     #   molfile keeps SDF R-group annotations (pyPept round-trip)
    rgroups[], rgroup_idx[], attachment_idx[]   #   mirrors pyPept monomer SDF

# ── dgene ──────────────────────────────────────────────────────
class Genome_Sequence < AuditModel:             # seq_id PK; organism_id → FK(Organism)
class ID_Pub < AuditModel:                      # pub id mappings
class ID_Sequence < AuditModel:                 # seq_id → FK(Genome_Sequence)
class WGS_FastQC < AuditModel:                  # QC metrics per sequence
class WGS_CheckM < AuditModel:                  # CheckM completeness/contamination
class Gene < AuditModel:                        # gene_id PK; genome → FK(Genome_Sequence)
class AMR_Genotype < AuditModel:                # AMR gene/determinant call

# ── dcollab ────────────────────────────────────────────────────
class Organisation < AuditModel:                # organisation_id PK; organisation_type → Dict
class Collab_User < AuditModel:                 # user_id PK; organisation_id → FK(Organisation)
class Collab_Group < AuditModel:                # group_id PK; organisation_id → FK(Organisation)
class Collab_Membership(models.Model):          # user_id → FK(Collab_User); group_id → FK(Collab_Group)
class Data_Source < AuditModel:                 # data_id PK; group_id → FK(Collab_Group)

# ── dsample (samples/compounds) ────────────────────────────────
class Project < AuditModel:                     # project_id PK; collab_* provenance
class Project_Membership(models.Model):         # project ↔ Collab_User
class Library < AuditModel:                     # library_id PK (compound library)
class Compound_Batch < AuditModel:              # cmpbatch_id PK ("CB…")
    structure_id → FK(Chem_Structure)           #   the registered structure (cross-schema)
    salt_code, smiles_extra, mw_extra, full_mw, full_mf
class COADD_Compound < AuditModel:              # compound_id PK ("C…")
    cmpbatch_id → OneToOne(Compound_Batch)      #   public compound = 1 batch
    # reg_* (curation L1): reg_smiles/mw/mf/structure, reg_amount, reg_volume, reg_conc, reg_solvent
    # std_* (curation L2): std_status/process/issues, std_smiles, std_nfrag, std_salt/ion/solvent/metal, std_mw/mf
    # smol (MolField), tfp2/ffp2/mfp2 (BfpField) — pgtrigger-populated (curation L3)
    # cpoz_sn, cpoz_id, coadd_id, chembl_id, spark_id; pub_status, pub_date
class ABase_Compound < AuditModel:              # compound_id PK (legacy ABase registry)
class ABase_Compound_Batch:                     # cmpbatch_id → OneToOne(Compound_Batch, primary_key=True)
class Library_Compound < AuditModel:            # cmpbatch_id → FK(Compound_Batch); library_id → FK(Library)
class Convert_ProjectID / Convert_CompoundID < AuditModel:   # Oracle migration maps

# ── dsample.models_base (abstract assay-data bases) ────────────
class CmpBatchList_Base < AuditModel:           # abstract — links results to compounds
    cmpbatch_lst = ArrayField()                 #   ≤4 Compound_Batch IDs
    n_cmpbatches = SmallIntegerField()
    cmpbatch_id → FK(Compound_Batch)            #   set when single compound
class Sample_Base < CmpBatchList_Base:          # abstract — adds concs/concs_units/concs_types arrays
class Comb_CmpBatchList_Base < AuditModel:      # abstract — synergy: drug + potentiator batch lists

# ── dplate ─────────────────────────────────────────────────────
class Labware < AuditModel:                     # labware_id PK
class Plate < AuditModel:                       # plate_id PK; labware_id → FK(Labware)
class TestPlate < Plate:                        # test plate (screen readout)
class TestWell < Sample_Base:                   # plate_id → FK(TestPlate); test_orgbatch_id → FK(Organism_Batch)
class MasterPlate < Plate:                      # master/stock plate
class MasterWell < Sample_Base:                 # plate_id → FK(MasterPlate); cmpbatch_id → FK(Compound_Batch)

# ── dscreen ────────────────────────────────────────────────────
class Screen_Run < AuditModel:                  # run_id PK ("PSR…"/"HCR…"/"QCR…"); organism/cell, date
class Assay < AuditModel:                       # assay_id PK; assay name/readout/classes
class AssayData_MIC < CmpBatchList_Base:        # run_id → FK(Screen_Run); assay_id → FK(Assay); testplate_id → FK(TestPlate)
class AssayData_CC50 < CmpBatchList_Base:       #   (dose-response: CC50)
class AssayData_HC50 < CmpBatchList_Base:       #   (dose-response: HC50)
class AssayData_SynergyMIC < Comb_CmpBatchList_Base:   # synergy MIC
class AssayData_SynergyIsobol < Comb_CmpBatchList_Base: # synergy isobologram

# ── dsummary (aggregates) ──────────────────────────────────────
class Summary_CmpBatch[_Inhib|_Doseresp] < CmpBatchList_Base   # per-batch aggregates
class Summary_Structure < AuditModel            # structure_id = OneToOne(Chem_Structure, primary_key=True)
class Summary_Structure[_Inhib|_Doseresp] < AuditModel          # structure_id → FK(Chem_Structure)
```

## 5. Common CLI Commands

```bash
# Environment
conda activate dj61py314

# Run / check
python manage.py runserver 0.0.0.0:8000          # dev
python manage.py check                            # config sanity

# Migrations — ONE ALIAS PER APP (multi-schema DB)
python manage.py makemigrations <app>             # e.g. dsample, dchem, dscreen…
python manage.py migrate <app> --database <app>   # migrate app into its own schema
python manage.py migrate                          # default schema only (apputil/auth)
python manage.py migrate --run-syncdb             # tables without migrations

# Auth
python manage.py createsuperuser

# Seeds / imports / processes
python manage.py load_menu                                    # seed menus
python manage.py import_pypept_monomers --path dbiologic/monomers/pyPept_Monomers.sdf
python manage.py upload_samples | upload_abase | upload_collab | upload_prepsheet
python manage.py reg_compounds                               # structure registration
python manage.py process_testplates                          # dscreen plate processing
python manage.py rename_orgbatches | rename_cellbatches | rename_cmpbatches | rename_abasebatches

# Background worker (django-tasks-db) & cron/backups
python manage.py db_worker                    # task queue worker
python manage.py dbbackup -z                  # backup default DB (django-dbbackup)
python manage.py crontab add                  # install cron jobs

# Tests (run per-app; set --settings if needed)
python manage.py test tests.unit_tests.test_apputil
python manage.py test tests.unit_tests.test_ddrug
python manage.py test tests.unit_tests.test_dplate

# Frontend (Ketcher) — output to static/js/ketcher3/
cd frontend/ketcher
npm install && npm run build
```
