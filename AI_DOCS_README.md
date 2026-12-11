# AI Docs — Usage, File Location & Maintenance

Companion to `CONTEXT.md` and the `AI_INSTRUCTIONS_*.md` files. Explains where they live, how to use them in VS Code Copilot Chat (DeepSeek), and how to keep them accurate.

## File inventory (all in the project root `adjCOADD/`)

| File | Purpose | Load when… |
|---|---|---|
| `CONTEXT.md` | Whole-project orientation (stack, tree, patterns, models, CLI) | starting **any** session on this repo |
| `AI_INSTRUCTIONS_models.md` | Model authoring rules | creating/editing `<app>/models.py`, migrations |
| `AI_INSTRUCTIONS_views_api.md` | Views, templates, DRF API rules | creating/editing `views.py`, `urls.py`, `serializers.py` |
| `AI_INSTRUCTIONS_chemistry.md` | RDKit / django-rdkit / Ketcher rules | touching `dchem`, `smol`/`mfp2`, structure search, `frontend/ketcher` |
| `AI_INSTRUCTIONS_peptides.md` | pyPept / Biopython / BILN-HELM-FASTA rules | touching `dbiologic`, `applib/bio/biln.py`, `Monomer` |

## File location (recommended)

- Keep **all five files at the repository root** (`D:\Code\zdjCode\adjCOADD\`), next to `manage.py`.
  - Copilot's `@workspace` / `#file` discovery and VS Code's file search both work naturally from the root.
  - Do **not** bury them in `zdoc/` — that folder is for setup/deployment docs, not AI context.
- `CONTEXT.md` is the entry point; it cross-references the split files, so the assistant can follow links when it needs deeper rules.

## How to use with Copilot Chat in VS Code (DeepSeek)

DeepSeek models have a limited context window, so **load the smallest relevant file, not everything**:

1. **New chat on this repo** — first message:
   ```
   Read CONTEXT.md, then help me with …
   ```
   or attach it explicitly with `#file:CONTEXT.md`.
2. **Domain-specific task** — attach only the relevant split file:
   - models work → `#file:AI_INSTRUCTIONS_models.md`
   - views/API work → `#file:AI_INSTRUCTIONS_views_api.md`
   - chemistry/Ketcher → `#file:AI_INSTRUCTIONS_chemistry.md`
   - peptides/BILN → `#file:AI_INSTRUCTIONS_peptides.md`
3. **In VS Code settings** (optional): add the repo root to your workspace so `@workspace` indexing includes these files automatically.
4. Keep the files under ~200 lines each (they are) — concise files cost fewer tokens and reduce the chance the model misses a rule.

## Maintenance rules (keep them truthful)

- **Versions in `CONTEXT.md` §1 must match `requirements.txt`.** After any `conda install` / `pip install` / `conda env export`, diff §1 against the export and update it. This is the most common drift.
- **New app or model** → update `CONTEXT.md` §2 (tree) and §4 (models) + add rules to the relevant `AI_INSTRUCTIONS_*.md` if a new pattern appears.
- **New view/URL/API pattern** → update `AI_INSTRUCTIONS_views_api.md`.
- **Changed chemistry/peptide behaviour** (new trigger functions, new pyPept API, Ketcher upgrade) → update the corresponding split file.
- **Changed CLI** (new `manage.py` command) → update `CONTEXT.md` §5.
- A good habit: include these `.md` files in the same commit as any code change that affects them (treat docs as part of the change).
- The existing `adjCOADD_Blueprint_for_pubCOADD.md` is the long-form reference; `CONTEXT.md` is the condensed derivative. If architecture changes significantly, update the blueprint first, then re-derive `CONTEXT.md` from it.

## Windows + conda specifics (`dj61py314`)

- Activate the env before running Django commands in a terminal; Copilot Chat shell commands inherit the terminal's conda env — start any PowerShell run with `conda activate dj61py314`.
- Use Windows-style paths in all tooling; the project itself is platform-neutral (production deploys on Linux/gunicorn).
- `environment.yml` in the repo is **stale** (older py311 pin); `requirements.txt` is authoritative — do not regenerate from `environment.yml`.
