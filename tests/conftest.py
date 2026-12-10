from __future__ import annotations

import csv
from pathlib import Path

import pytest
import yaml

ROOT = Path(__file__).resolve().parents[1]

FLOAT_COLUMNS = (
    "plddt", "i_ptm", "i_pae", "rmsd",
    "entropy_bits", "top2_fraction", "frac_ala", "mpnn_score",
)


@pytest.fixture(scope="session")
def root() -> Path:
    return ROOT


@pytest.fixture(scope="session")
def config() -> dict:
    return yaml.safe_load((ROOT / "configs/pipeline.yaml").read_text())


@pytest.fixture(scope="session")
def designs() -> list[dict]:
    """All 160 designs, with the numeric columns parsed."""
    out = []
    with (ROOT / "data/analysis/designs_pooled.csv").open() as fh:
        for row in csv.DictReader(fh):
            design = dict(row)
            for key in FLOAT_COLUMNS:
                design[key] = float(design[key])
            design["binder_len"] = int(design["binder_len"])
            out.append(design)
    return out
