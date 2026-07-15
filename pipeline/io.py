"""Path helpers and verified-workbook selection."""

from __future__ import annotations

import warnings
from pathlib import Path
from typing import Any

import pandas as pd


def project_path(cfg: dict[str, Any], name: str | Path) -> str:
    """Resolve a config-relative path under project_dir."""
    p = Path(name)
    if p.is_absolute():
        return str(p)
    return str(Path(cfg["project_dir"]) / p)


def cfg_key(cfg: dict[str, Any], *names: str) -> str:
    """Read a string field from config.yaml."""
    for name in names:
        v = (cfg.get(name, "") or "").strip()
        if v:
            return v
    return ""


def mask_secret(value: str) -> str:
    v = (value or "").strip()
    if not v:
        return "(missing)"
    if len(v) <= 8:
        return "(set)"
    return f"{v[:4]}…{v[-4:]}"


def pick_verified_xlsx(
    root: Path,
    candidates: list[str],
    label: str,
    *,
    min_rows: int | None = None,
    warn_on_fallback: bool = True,
) -> Path:
    """Return the first existing workbook that passes optional row-count validation."""
    stale: list[tuple[str, int]] = []
    for i, name in enumerate(candidates):
        p = root / name
        if not p.is_file():
            continue
        n = len(pd.read_excel(p)) if min_rows is not None else 0
        if min_rows is not None and n < min_rows:
            stale.append((name, n))
            continue
        if i > 0 and warn_on_fallback:
            warnings.warn(
                f"{label}: using {name} (preferred {candidates[0]} not found under {root}). "
                "Re-run verification (OMIM keys: see KEY1/KEY2/KEY3 in config.yaml).",
                stacklevel=2,
            )
        return p

    if stale:
        parts = ", ".join(f"{name} ({n} rows)" for name, n in stale)
        raise RuntimeError(
            f"No complete {label} verification output under {root}.\n"
            f"  Expected: >= {min_rows} rows (matches your CSV export).\n"
            f"  Preferred file (not found or too small): {candidates[0]}\n"
            f"  Stale partial file(s) on disk: {parts}\n"
            "This usually means Verification has not finished for SNP yet "
            "(or OMIM keys were missing so you skipped re-verification).\n"
            "Fix: confirm KEY1/KEY2/KEY3 are filled in config.yaml -> run the Verification cell "
            f"-> see 'Saved: {candidates[0]}' ({min_rows}+ rows) -> then re-run Analytics."
        )
    raise FileNotFoundError(
        f"Missing {label} workbook under {root}. Tried: " + ", ".join(candidates)
    )
