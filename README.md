# LLM Phenotype–Gene/SNP Verification Pipeline

Reproducible pipeline for benchmarking four LLMs (Claude Sonnet 4.6, GPT-5.5,
Gemini 3 Flash Preview, DeepSeek V4 Flash) on phenotype-gene and
phenotype-SNP association generation, and verifying every generated
association against the GWAS Catalog and OMIM.

## Layout

| Path | Role |
|---|---|
| `config.yaml` | Paths, model list, OMIM API keys (gitignored — never commit this file) |
| `pipeline/config.py` | Loads `config.yaml` into notebook-style globals |
| `pipeline/io.py` | Path helpers, verified-workbook selection |
| `pipeline/plot_style.py` | Shared matplotlib defaults |
| `pipeline/runner.py` | Loads `verification_engine.py` fresh from disk on each call |
| `pipeline/verification_engine.py` | Core GWAS + OMIM verification logic (evidence fusion, Ensembl checks, phenotype normalization) |
| `JAMIA_abstract_all_file/8models_Generation.ipynb` | Generates the raw phenotype-gene/SNP associations from each LLM |
| `JAMIA_abstract_all_file/LLM_CODE_ai_verified_final.ipynb` | Main pipeline: loads generated CSVs, runs verification, produces manuscript tables/figures |
| `JAMIA_abstract_all_file/generate_euler.py` | Builds the Figure 6 area-proportional Euler diagrams; verifies every region count against pandas before rendering |
| `JAMIA_abstract_all_file/nvenn_render_panel.R` | Renders one Euler panel via nVennR; called by `generate_euler.py` per panel |
| `model_evidence_chi_square.py` | Standalone chi-square significance tests across models |
| `run_all.py` | Executes the main notebook end-to-end from the command line |

## Quick start

```bash
pip install -r requirements.txt

# 1. Copy config.yaml and fill in your own OMIM API keys (never commit this file)
vim config.yaml

# 2. Download the GWAS Catalog associations file (not committed — too large)
#    https://www.ebi.ac.uk/gwas/api/search/downloads/alternative
#    Save it at the path given by gwas_catalog_tsv in config.yaml

# Option A: run the notebook top to bottom
jupyter notebook JAMIA_abstract_all_file/LLM_CODE_ai_verified_final.ipynb

# Option B: CLI
python run_all.py
python run_all.py --only verify   # single stage

# Figure 6 (Euler diagrams) — requires R with nVennR, jsonlite, rsvg installed
python JAMIA_abstract_all_file/generate_euler.py
```

`8models_Generation.ipynb` calls four LLM providers directly and needs its
own API keys set in the environment (`OPENAI_API_KEY`, `ANTHROPIC_API_KEY`,
`GOOGLE_API_KEY` or `GEMINI_API_KEY`, `DEEPSEEK_API_KEY`). Only run it if
you want to regenerate the raw model outputs from scratch — the rest of
the pipeline consumes the CSVs it produces.

## Pipeline stages (notebook sections)

1. **Configuration** — load `config.yaml`
2. **Data preparation, verification & analytics** — one continuous section:
   - Load per-model, per-task CSVs into combined gene/SNP workbooks
   - GWAS Catalog + OMIM verification with Strong/Moderate/Weak/None evidence tiers
   - Structured tables, documentation-rate heatmaps, and manuscript figures
3. **Statistical tests** — chi-square model comparisons with Bonferroni correction

## OMIM API keys

Never commit real keys. Set them in your local `config.yaml` (already
gitignored):

| Field | Used for |
|---|---|
| `omim_api_key_snp` | SNP-task verification |
| `omim_api_key_gene` | Gene-task verification (primary) |
| `omim_api_key_gene_backup` | Gene-task verification (fallback when the primary key is rate-limited) |

If a key was ever committed to git history, rotate it at
[OMIM](https://www.omim.org/api) before making the repository public.
