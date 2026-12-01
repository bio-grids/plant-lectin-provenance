"""Shared I/O: paths, Asia/Dhaka timestamps and YAML loading."""

from __future__ import annotations

from datetime import datetime, timedelta, timezone
from pathlib import Path
from typing import Any

import yaml


REPO_ROOT = Path(__file__).resolve().parents[2]
STUDY_ROOT = REPO_ROOT / "lectin_provenance"
LIT_DIR = STUDY_ROOT / "data" / "literature"
SEQ_DIR = STUDY_ROOT / "data" / "sequences"
ALIGN_DIR = SEQ_DIR / "alignments"
PHYLO_DIR = SEQ_DIR / "phylogeny"
STRUCT_DIR = STUDY_ROOT / "data" / "structures"
TABLES_DIR = STUDY_ROOT / "outputs" / "tables"
FIG_DIR = STUDY_ROOT / "outputs" / "figures"
SI_DIR = STUDY_ROOT / "outputs" / "si"
SEQ_CACHE = REPO_ROOT / "lectin_provenance" / "data" / "downloads" / "sequence_records"
STRUCT_CACHE = REPO_ROOT / "lectin_provenance" / "data" / "downloads" / "study_structures"
DHAKA_TZ = timezone(timedelta(hours=6))


def now_dhaka() -> datetime:
    """Return timezone-aware current timestamp in Asia/Dhaka (UTC+06:00)."""
    return datetime.now(timezone.utc).astimezone(DHAKA_TZ)


def load_yaml(path: Path | str) -> dict[str, Any]:
    """Load a YAML mapping."""
    with Path(path).open("r", encoding="utf-8") as handle:
        data = yaml.safe_load(handle)
    if not isinstance(data, dict):
        raise ValueError(f"Expected YAML mapping in {path}, got {type(data).__name__}")
    return data


def resolve_config_path(rel_or_abs: Path | str) -> Path:
    """Resolve a config path relative to STUDY_ROOT or REPO_ROOT."""
    path = Path(rel_or_abs)
    if path.is_absolute():
        return path
    if (REPO_ROOT / path).exists():
        return REPO_ROOT / path
    return STUDY_ROOT / path
