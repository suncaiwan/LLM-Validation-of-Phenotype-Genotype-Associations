# LLM Phenotype–Genotype Association Validation

Code and supplementary data for *Assessing the Reliability of LLM-Generated
Phenotype–Genotype Associations Through External Validation*.

Four LLMs (Claude Sonnet 4.6, GPT-5.5, Gemini 3 Flash Preview, DeepSeek V4 Flash)
generated phenotype–gene and phenotype–SNP associations, and each association was
verified against the GWAS Catalog and OMIM.

## Repository layout

| Path | Contents |
|---|---|
| `data/` | Supplementary Data S1–S5 |
| `analysis/` | Table 3, Supplementary Tables S5–S6, Figures 3–5 |
| `figures/` | Figure 6 |
| `notebooks/generation.ipynb` | Generation of associations from the four models |
| `notebooks/verification_analysis.ipynb` | GWAS Catalog and OMIM verification and summary tables |
| `pipeline/` | Verification engine and shared helpers |
| `supplementary_runs/` | Search-off, few-shot and repeated-run generation; search source classification |
| `run_all.py` | Runs the verification notebook from the command line |

## Supplementary data

| File | Contents |
|---|---|
| `Supplementary_Data_S1` | Full phenotype–gene relation-level validation output |
| `Supplementary_Data_S2` | Full phenotype–SNP relation-level validation output |
| `Supplementary_Data_S3` | Phenotype normalization and ontology mapping results |
| `Supplementary_Data_S4` | Manual validation of 300 sampled associations |
| `Supplementary_Data_S5` | Web search sources and classification of unmatched associations in the supplementary runs |

## Reproducing the statistics and figures

These scripts read `data/` and write to `results/`. No API keys are needed.

```bash
pip install -r requirements.txt
cd analysis
python tables.py     # Table 3, Supplementary Tables S5 and S6
python figure3.py
python figure4.py
python figure5.py
cd ..
python figures/generate_euler.py    # Figure 6; requires R with nVennR, jsonlite and rsvg
```

## Running verification

1. Copy `config.example.yaml` to `config.yaml` and add your OMIM API keys.
2. Download the [GWAS Catalog associations file](https://www.ebi.ac.uk/gwas/api/search/downloads/alternative)
   to the path set by `gwas_catalog_tsv`.
3. Run `python run_all.py`, or open `notebooks/verification_analysis.ipynb`.

## Running generation

Set `OPENAI_API_KEY`, `ANTHROPIC_API_KEY`, `GOOGLE_API_KEY` and `DEEPSEEK_API_KEY`
in the environment, then run `notebooks/generation.ipynb`. For the supplementary
experiments:

```bash
cd supplementary_runs
python run.py --models gpt-5.5 claude-sonnet-4-6 gemini-3-flash-preview deepseek-v4-flash \
              --configs baseline_r1 baseline_r2 baseline_r3 search_off fewshot
python sources.py --glob "runs/*/*.json" --out sources.csv
```

Raw API responses are not included in this repository. The sources they returned
are listed in Supplementary Data S5.

## License

MIT. See `LICENSE`.
