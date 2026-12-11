"""Configuration loader and reproducibility utilities for GutFunction Atlas."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

PROJECT_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG_PATH = PROJECT_ROOT / "config" / "config.yaml"


def load_config(config_path: str | Path | None = None) -> dict[str, Any]:
    """Load YAML configuration and resolve relative project paths."""
    path = Path(config_path) if config_path else DEFAULT_CONFIG_PATH
    with path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)

    paths = cfg.get("paths", {})
    resolved_paths: dict[str, str] = {}
    for key, rel_val in paths.items():
        p = Path(rel_val)
        resolved_paths[key] = str(p if p.is_absolute() else (PROJECT_ROOT / p))
    cfg["resolved_paths"] = resolved_paths
    return cfg


def ensure_output_dirs(cfg: dict[str, Any]) -> None:
    """Create configured output directories if they do not exist."""
    for dir_path in cfg.get("resolved_paths", {}).values():
        Path(dir_path).mkdir(parents=True, exist_ok=True)
