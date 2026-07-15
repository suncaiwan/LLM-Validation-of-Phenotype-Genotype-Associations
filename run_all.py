#!/usr/bin/env python3
"""
Run the full LLM verification pipeline (notebook-equivalent, top to bottom).

Usage:
    python run_all.py
    python run_all.py --config /path/to/config.yaml
    python run_all.py --only prepare|verify|analytics|stats
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import nbformat
from nbconvert.preprocessors import ExecutePreprocessor


ROOT = Path(__file__).resolve().parent
DEFAULT_NOTEBOOK = ROOT / "JAMIA_abstract_all_file" / "LLM_CODE_ai_verified_final.ipynb"

STAGE_MARKERS = {
    "prepare": "## 2. Data preparation",
    "verify": "### Verification",
    "analytics": "### Analytics",
    "stats": "## 3. Statistical tests",
}


def _cell_text(cell) -> str:
    return "".join(cell.get("source", []))


def _slice_notebook(nb, only: str | None):
    if only is None:
        return nb
    start_md = STAGE_MARKERS.get(only)
    if not start_md:
        raise SystemExit(f"Unknown stage {only!r}. Choose from: {', '.join(STAGE_MARKERS)}")

    start_idx = None
    for i, cell in enumerate(nb.cells):
        if cell.cell_type == "markdown" and start_md in _cell_text(cell):
            start_idx = i
            break
    if start_idx is None:
        raise SystemExit(f"Stage marker not found in notebook: {start_md}")

    # Always keep intro + config cells before the stage.
    config_idx = 0
    for i, cell in enumerate(nb.cells):
        if cell.cell_type == "markdown" and "## 1. Configuration" in _cell_text(cell):
            config_idx = i
            break

    keep = nb.cells[: config_idx + 1]  # intro + config header
    # add config code cell(s) until first prep markdown
    j = config_idx + 1
    while j < len(nb.cells):
        keep.append(nb.cells[j])
        if nb.cells[j].cell_type == "markdown" and "## 2." in _cell_text(nb.cells[j]):
            break
        j += 1

    keep.extend(nb.cells[start_idx:])
    nb.cells = keep
    return nb


def main() -> int:
    parser = argparse.ArgumentParser(description="Execute the LLM verification pipeline notebook.")
    parser.add_argument("--config", type=Path, default=ROOT / "config.yaml", help="Path to config.yaml")
    parser.add_argument("--notebook", type=Path, default=DEFAULT_NOTEBOOK, help="Pipeline notebook")
    parser.add_argument(
        "--only",
        choices=sorted(STAGE_MARKERS),
        default=None,
        help="Run a single pipeline stage (still executes config/imports first)",
    )
    parser.add_argument("--timeout", type=int, default=7200, help="Per-notebook execution timeout (seconds)")
    args = parser.parse_args()

    if not args.notebook.is_file():
        print(f"Notebook not found: {args.notebook}", file=sys.stderr)
        return 1
    if not args.config.is_file():
        print(f"Config not found: {args.config}", file=sys.stderr)
        return 1

    nb = nbformat.read(args.notebook, as_version=4)
    nb = _slice_notebook(nb, args.only)

    # Inject config path for the first config cell.
    for cell in nb.cells:
        if cell.cell_type == "code" and "load_config" in _cell_text(cell):
            cell.source = (
                f'_cfg = load_config("{args.config.resolve()}")\n'
                "apply_config_to_globals(_cfg, globals())\n"
            )
            break

    ep = ExecutePreprocessor(timeout=args.timeout, kernel_name="python3")
    print(f"Executing {args.notebook.name} (stage={args.only or 'all'}) …")
    ep.preprocess(nb, {"metadata": {"path": str(ROOT)}})
    print("Pipeline finished successfully.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
