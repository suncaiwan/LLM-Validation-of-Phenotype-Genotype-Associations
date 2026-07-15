"""Load and configure the verification engine from config."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Callable

import pandas as pd

from pipeline.io import cfg_key


def _table_paths(g: dict[str, Any]) -> list[tuple[str, str, str]]:
    return [
        (g["GENE_INPUT_XLSX"], g["GENE_OUTPUT_XLSX"], "gene"),
        (g["SNP_INPUT_XLSX"], g["SNP_OUTPUT_XLSX"], "snp"),
    ]


def preflight_verification(cfg: dict[str, Any], g: dict[str, Any], modes=None) -> dict[str, Any]:
    """Inspect inputs, OMIM keys, and rough runtime before verification runs."""
    if modes is None:
        want = {"gene", "snp"}
    else:
        want = {m for m in modes}

    omim_snp = cfg_key(cfg, "omim_api_key_snp") or cfg_key(cfg, "omim_api_key")
    omim_gene = cfg_key(cfg, "omim_api_key_gene") or cfg_key(cfg, "omim_api_key")
    omim_backup = cfg_key(cfg, "omim_api_key_gene_backup") or omim_gene

    delay = float(g.get("OMIM_ROW_DELAY_SEC", 3.0))
    tables: list[dict[str, Any]] = []
    missing_inputs: list[str] = []
    est_omim_sec = 0.0

    for input_xlsx, output_xlsx, mode in _table_paths(g):
        if mode not in want:
            continue
        row: dict[str, Any] = {
            "mode": mode,
            "input": input_xlsx,
            "output": output_xlsx,
            "input_exists": Path(input_xlsx).is_file(),
            "rows": 0,
        }
        if row["input_exists"]:
            row["rows"] = len(pd.read_excel(input_xlsx))
            key = omim_snp if mode == "snp" else omim_gene
            if key:
                est_omim_sec += row["rows"] * delay
        else:
            missing_inputs.append(input_xlsx)
        tables.append(row)

    return {
        "modes": sorted(want),
        "omim_will_call_api": bool((omim_snp and "snp" in want) or (omim_gene and "gene" in want)),
        "estimated_omim_minutes": est_omim_sec / 60.0,
        "tables": tables,
        "missing_inputs": missing_inputs,
    }


def print_verification_preflight(cfg: dict[str, Any], g: dict[str, Any], modes=None) -> dict[str, Any]:
    """Print a human-readable preflight summary; return the structured report."""
    report = preflight_verification(cfg, g, modes=modes)
    print("=== Verification preflight ===")
    print(f"Modes: {', '.join(report['modes'])}")
    if not report["omim_will_call_api"]:
        print(
            "WARNING: OMIM API keys are empty in config.yaml — OMIM API will not be called. "
            "Set omim_api_key_snp / omim_api_key_gene / omim_api_key_gene_backup."
        )
    else:
        print(f"Estimated OMIM pacing time (row delay only): ~{report['estimated_omim_minutes']:.0f} minutes")
    for t in report["tables"]:
        status = f"{t['rows']} rows" if t["input_exists"] else "MISSING"
        print(f"  [{t['mode']}] input: {Path(t['input']).name} ({status})")
        print(f"       output: {Path(t['output']).name}")
    if report["missing_inputs"]:
        print("ERROR: Re-run 'Load CSV and export workbooks' first. Missing:")
        for p in report["missing_inputs"]:
            print(f"  - {p}")
    print("==============================")
    return report


def _apply_engine_config(cfg: dict[str, Any], g: dict[str, Any]) -> None:
    """Inject config into globals after exec (engine module defaults would otherwise clobber these)."""
    g["VERBOSE"] = bool(cfg.get("verbose", g.get("VERBOSE", False)))
    g["RUN_VERIFICATION_MODES"] = cfg.get("run_verification_modes", g.get("RUN_VERIFICATION_MODES"))

    g["OMIM_API_KEY"] = cfg_key(cfg, "omim_api_key")
    g["OMIM_API_KEY_GENE"] = cfg_key(cfg, "omim_api_key_gene")
    g["OMIM_API_KEY_SNP"] = cfg_key(cfg, "omim_api_key_snp")

    g["OMIM_API_KEY_1"] = g["OMIM_API_KEY_SNP"] or g["OMIM_API_KEY"]
    g["OMIM_API_KEY_2"] = g["OMIM_API_KEY_GENE"] or g["OMIM_API_KEY"]
    g["OMIM_API_KEY_3"] = cfg_key(cfg, "omim_api_key_gene_backup") or g["OMIM_API_KEY_2"]

    g["TABLES"] = _table_paths(g)


def load_and_configure_engine(cfg: dict[str, Any], g: dict[str, Any]) -> Callable[..., None]:
    """Read verification_engine.py, exec into ``g`` with OMIM keys from config.yaml only."""
    engine_path = Path(__file__).resolve().parent / "verification_engine.py"
    source = engine_path.read_text(encoding="utf-8")

    exec(compile(source, str(engine_path), "exec"), g)
    _apply_engine_config(cfg, g)
    return g["run_verification_pipeline"]
