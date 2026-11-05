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
                "Re-run verification.",
                stacklevel=2,
            )
        return p

    if stale:
        parts = ", ".join(f"{name} ({n} rows)" for name, n in stale)
        raise RuntimeError(
            f"No complete {label} verification output under {root}.\n"
            f"  Expected at least {min_rows} rows.\n"
            f"  Files found with fewer rows: {parts}\n"
            "Run the verification cell, then re-run the analytics cells."
        )
    raise FileNotFoundError(
        f"Missing {label} workbook under {root}. Tried: " + ", ".join(candidates)
    )
