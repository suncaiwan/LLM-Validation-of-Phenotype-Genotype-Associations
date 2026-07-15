"""Load pipeline configuration from config.yaml."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from pipeline.io import cfg_key, project_path

_DEFAULT_CONFIG = Path(__file__).resolve().parent.parent / "config.yaml"


def load_config(path: str | Path | None = None) -> dict[str, Any]:
    """Load YAML config and resolve project_dir to an absolute Path."""
    cfg_path = Path(path) if path else _DEFAULT_CONFIG
    with cfg_path.open(encoding="utf-8") as f:
        cfg: dict[str, Any] = yaml.safe_load(f)

    project_dir = Path(cfg.get("project_dir", ".")).expanduser()
    if not project_dir.is_absolute():
        project_dir = (cfg_path.parent / project_dir).resolve()
    cfg["project_dir"] = project_dir
    cfg["_config_path"] = cfg_path.resolve()
    return cfg


def apply_config_to_globals(cfg: dict[str, Any], g: dict[str, Any]) -> None:
    """Map config.yaml keys to notebook-style global variables."""
    pd = cfg["project_dir"]
    g["PROJECT_DIR"] = pd
    g["ALLOWED_MODELS"] = list(cfg["models"])
    g["TASK_ORDER_SIX"] = list(cfg["task_order"])
    g["TASK_DISPLAY_NAMES"] = dict(cfg["task_display_names"])
    g["_TASK_FILES"] = list(cfg["task_files"])
    g["_MODEL_PREFIX_BY_MODEL"] = dict(cfg["model_file_prefix"])

    prefixes = [cfg["model_file_prefix"][m] for m in cfg["models"]]
    g["active_prefixes"] = prefixes
    g["FILES"] = [str(pd / f"{prefix}{name}") for prefix in prefixes for name in cfg["task_files"]]

    g["GENE_INPUT_XLSX"] = project_path(cfg, cfg["gene_input_xlsx"])
    g["SNP_INPUT_XLSX"] = project_path(cfg, cfg["snp_input_xlsx"])
    g["GENE_OUTPUT_XLSX"] = project_path(cfg, cfg["gene_output_xlsx"])
    g["SNP_OUTPUT_XLSX"] = project_path(cfg, cfg["snp_output_xlsx"])
    g["SUMMARY_XLSX"] = project_path(cfg, cfg.get("summary_xlsx", "verification_structured_summary.xlsx"))

    g["GWAS_CATALOG_TSV"] = str(pd / cfg["gwas_catalog_tsv"])
    g["GWAS_CATALOG_URL"] = cfg.get("gwas_catalog_url", "")
    g["VERIFICATION_SCOPE"] = cfg.get("verification_scope", "both")
    g["RUN_VERIFICATION_MODES"] = cfg.get("run_verification_modes")
    g["VERBOSE"] = bool(cfg.get("verbose", False))
    g["EXPORT_AUDIT"] = bool(cfg.get("export_audit", True))

    g["OMIM_API_KEY"] = cfg_key(cfg, "omim_api_key")
    g["OMIM_API_KEY_GENE"] = cfg_key(cfg, "omim_api_key_gene")
    g["OMIM_API_KEY_SNP"] = cfg_key(cfg, "omim_api_key_snp")
    g["OMIM_API_KEY_GENE_BACKUP"] = cfg_key(cfg, "omim_api_key_gene_backup")

    g["USE_JAMIA_SUPPLEMENTARY_FOR_FIGURES"] = bool(cfg.get("use_jamia_supplementary_for_figures", False))
    jamia_dir = pd / cfg.get("jamia_supplement_dir", "JAMIA_abstract_all_file")
    g["JAMIA_SUPPLEMENT_DIR"] = jamia_dir
    g["JAMIA_GENE_XLSX"] = jamia_dir / cfg.get("jamia_gene_xlsx", "Supplementary Data S1.xlsx")
    g["JAMIA_SNP_XLSX"] = jamia_dir / cfg.get("jamia_snp_xlsx", "Supplementary Data S2.xlsx")

    g["FIGURE_EXPORT_DIR"] = pd / cfg.get("figure_export_dir", "figure_exports")
    g["NVENN_SVG_DIR"] = pd / cfg.get("nvenn_svg_dir", "nvenn_raw_svg")
