from __future__ import annotations

import pytest

from tnfa_minibinder.selection import (
    compare_variants,
    dedupe_key,
    rank_key,
    run_composition,
    select,
    select_diversity_capped,
)


def test_rank_key_orders_by_the_prespecified_criteria():
    better = {"i_pae": 10.0, "i_ptm": 0.5, "rmsd": 1.0}
    worse_pae = {"i_pae": 11.0, "i_ptm": 0.9, "rmsd": 0.5}
    assert rank_key(better) < rank_key(worse_pae), "i_pae must dominate"


def test_rank_key_breaks_ties_on_iptm_descending():
    high = {"i_pae": 10.0, "i_ptm": 0.6, "rmsd": 2.0}
    low = {"i_pae": 10.0, "i_ptm": 0.4, "rmsd": 1.0}
    assert rank_key(high) < rank_key(low), "higher i_ptm must win a tie"


def test_rank_key_breaks_remaining_ties_on_rmsd_ascending():
    tight = {"i_pae": 10.0, "i_ptm": 0.5, "rmsd": 1.0}
    loose = {"i_pae": 10.0, "i_ptm": 0.5, "rmsd": 3.0}
    assert rank_key(tight) < rank_key(loose)


def test_rank_key_raises_on_a_missing_metric():
    with pytest.raises(KeyError):
        rank_key({"i_pae": 1.0, "i_ptm": 0.5})


def test_selection_returns_the_configured_count(designs, config):
    assert len(select(designs, config)) == config["selection"]["n_submissions"]


def test_selection_reproduces_the_campaign_composition(designs, config):
    slots = select(designs, config)
    assert run_composition(slots) == {"run3": 11, "run1": 6, "run2": 3}


def test_selection_reproduces_the_backbone_count(designs, config):
    slots = select(designs, config)
    assert len({s.backbone_id for s in slots}) == 12


def test_selection_reproduces_the_ipae_span(designs, config):
    slots = select(designs, config)
    assert round(slots[0].design["i_pae"], 2) == 15.99
    assert round(slots[-1].design["i_pae"], 2) == 25.58


def test_the_top_design_is_the_one_reported(designs, config):
    slots = select(designs, config)
    top = slots[0].design
    assert top["run"] == "run3"
    assert round(top["i_ptm"], 3) == 0.520
    assert top["binder_len"] == 77


def test_every_selected_row_is_flagged(designs, config):
    slots = select(designs, config)
    assert all(not s.meets_bar for s in slots)
    assert all("does not meet" in s.rationale for s in slots)


def test_selection_ranks_the_unfiltered_pool(designs, config):
    assert select(designs, config)


def test_ranks_are_dense_and_ordered(designs, config):
    slots = select(designs, config)
    assert [s.rank for s in slots] == list(range(1, len(slots) + 1))


def test_selection_drops_duplicate_sequences(config):
    pool = [
        {"id": "a", "seq_sha256": "same", "backbone_id": "b1",
         "i_pae": 1.0, "i_ptm": 0.9, "rmsd": 1.0, "plddt": 0.9},
        {"id": "b", "seq_sha256": "same", "backbone_id": "b2",
         "i_pae": 2.0, "i_ptm": 0.9, "rmsd": 1.0, "plddt": 0.9},
        {"id": "c", "seq_sha256": "other", "backbone_id": "b3",
         "i_pae": 3.0, "i_ptm": 0.9, "rmsd": 1.0, "plddt": 0.9},
    ]
    chosen = [s.design["id"] for s in select(pool, config)]
    assert chosen == ["a", "c"]


def test_the_campaign_had_no_duplicate_sequences(designs):
    assert len({dedupe_key(d) for d in designs}) == len(designs) == 160


def test_dedupe_prefers_the_sequence_when_present():
    assert dedupe_key({"sequence": "ACDE", "seq_sha256": "xyz"}) == "ACDE"


def test_dedupe_raises_without_either():
    with pytest.raises(KeyError, match="seq_sha256"):
        dedupe_key({"id": "a"})


def test_the_diversity_cap_changes_almost_nothing(designs, config):
    report = compare_variants(designs, config)
    assert report["prespecified"]["n_backbones"] == 12
    assert report["diversity_capped"]["n_backbones"] == 13
    assert report["top_design_unchanged"]


def test_the_diversity_cap_is_honoured(designs, config):
    slots = select_diversity_capped(designs, config)
    cap = config["selection"]["diversity_cap_per_backbone"]
    counts: dict[str, int] = {}
    for slot in slots:
        counts[slot.backbone_id] = counts.get(slot.backbone_id, 0) + 1
    assert max(counts.values()) <= cap


def test_pooling_runs_matters(designs, config):
    slots = select(designs, config)
    from_run1 = [s for s in slots if s.design["run"] == "run1"]
    assert len(from_run1) == 6
    assert any(s.rank in (2, 3) for s in from_run1)
