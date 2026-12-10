from __future__ import annotations

import pytest

from tnfa_minibinder.filters import (
    PRESPECIFIED_BAR,
    FilterStack,
    build_default_stack,
    build_geometry_stack,
    meets_prespecified_bar,
)


def _passing_design() -> dict:
    return {
        "id": "synthetic_pass",
        "binder_len": 70,
        "entropy_bits": 3.5,
        "sequence": "DEKRAVLYTGNQSWFMDEKRAVLYTGNQSWFMDEKRAVLYTGNQSWFMDEKRAVLYTGNQSWFMDEKRAV",
        "i_pae": 8.0,
        "plddt": 0.85,
        "i_ptm": 0.60,
        "rmsd": 1.5,
    }


def test_a_synthetic_design_can_pass_the_bar():
    assert meets_prespecified_bar(_passing_design())


def test_each_threshold_is_load_bearing():
    for key, breaking in (
        ("i_pae", 10.1),
        ("plddt", 0.79),
        ("i_ptm", 0.49),
        ("rmsd", 2.1),
    ):
        design = _passing_design()
        design[key] = breaking
        assert not meets_prespecified_bar(design), f"{key} is not being checked"


def test_the_bar_raises_on_a_missing_metric():
    design = _passing_design()
    del design["i_ptm"]
    with pytest.raises(KeyError):
        meets_prespecified_bar(design)


def test_a_filter_raises_rather_than_passing_a_missing_metric(config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    design = _passing_design()
    design["i_pae"] = None
    with pytest.raises(KeyError, match="interface_pae_gate"):
        stack.apply([design])


def test_no_design_in_the_campaign_met_the_bar(designs, config):
    bar = config["filters"]["prespecified_bar"]
    assert sum(meets_prespecified_bar(d, bar) for d in designs) == 0


def test_the_committed_bar_column_is_derivable(designs, config):
    bar = config["filters"]["prespecified_bar"]
    for design in designs:
        stored = design["meets_prespecified_bar"].strip().lower() == "true"
        assert stored == meets_prespecified_bar(design, bar), design["id"]


def test_an_empty_survivor_list_is_legal(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    assert stack.apply(designs, upto_stage="struct_filter") == []


def test_the_funnel_reconciles(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    stack.apply(designs, upto_stage="struct_filter")
    assert stack.funnel
    assert stack.funnel[0].entered == len(designs)
    for previous, current in zip(stack.funnel, stack.funnel[1:], strict=False):
        assert current.entered == previous.survived


def test_a_filter_runs_exactly_once(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    stack.apply(designs, upto_stage="seq_filter")
    rows_after_first = len(stack.funnel)
    stack.apply(designs, upto_stage="seq_filter")
    assert len(stack.funnel) == rows_after_first


def test_pending_reports_filters_not_reached(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    stack.apply(designs, upto_stage="seq_filter")
    assert "interface_pae_gate" in stack.pending


def test_rejections_record_why(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    stack.apply(designs, upto_stage="struct_filter")
    assert stack.rejections
    reasons = {r for reasons in stack.rejections.values() for r in reasons}
    assert "sequence_entropy_floor" in reasons


def test_entropy_filter_reads_either_source(config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    from_column = {"id": "a", "binder_len": 70, "entropy_bits": 3.9}
    assert stack.apply([from_column], upto_stage="seq_filter") == [from_column]


def test_entropy_filter_raises_when_neither_source_is_present(config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    with pytest.raises(KeyError, match="entropy_bits"):
        stack.apply([{"id": "a", "binder_len": 70}], upto_stage="seq_filter")


def test_skip_rejects_an_unknown_filter_name(config):
    with pytest.raises(ValueError, match="skip names no filter"):
        build_default_stack(config, skip=["not_a_filter"])


def test_geometry_stack_rejects_a_single_helix(config):
    stack = build_geometry_stack(config)
    rod = {
        "id": "run1_like",
        "end_to_end_ratio": 0.95,
        "n_segments": 1,
        "rg_ratio": 1.49,
        "target_contacts": 60,
    }
    assert stack.apply([rod]) == []
    assert "not_single_helix" in stack.rejections["run1_like"]


def test_geometry_stack_keeps_a_bundle(config):
    stack = build_geometry_stack(config)
    bundle = {
        "id": "run3_like",
        "end_to_end_ratio": 0.25,
        "n_segments": 3,
        "rg_ratio": 1.07,
        "target_contacts": 51,
    }
    assert stack.apply([bundle]) == [bundle]


def test_record_stage_loss_validates_the_stage(config):
    stack = FilterStack([], config)
    with pytest.raises(ValueError, match="unknown stage"):
        stack.record_stage_loss("not_a_stage", "x", 1, 1)


def test_funnel_markdown_renders(designs, config):
    stack = build_default_stack(config, skip=["no_cysteine"])
    stack.apply(designs, upto_stage="struct_filter")
    table = stack.funnel_markdown()
    assert "| Stage | Filter |" in table
    assert "sequence_entropy_floor" in table


def test_bar_constant_is_not_mutated_by_evaluation():
    before = dict(PRESPECIFIED_BAR)
    meets_prespecified_bar(_passing_design())
    assert PRESPECIFIED_BAR == before


def test_three_of_the_four_thresholds_were_cleared_individually(designs, config):
    bar = config["filters"]["prespecified_bar"]
    cleared = {
        "i_pae": sum(d["i_pae"] <= bar["i_pae_max"] for d in designs),
        "plddt": sum(d["plddt"] >= bar["plddt_min"] for d in designs),
        "i_ptm": sum(d["i_ptm"] >= bar["i_ptm_min"] for d in designs),
        "rmsd": sum(d["rmsd"] <= bar["rmsd_max"] for d in designs),
    }
    assert cleared == {"i_pae": 0, "plddt": 2, "i_ptm": 1, "rmsd": 1}
    assert all(sum(1 for n in (
        d["i_pae"] <= bar["i_pae_max"],
        d["plddt"] >= bar["plddt_min"],
        d["i_ptm"] >= bar["i_ptm_min"],
        d["rmsd"] <= bar["rmsd_max"],
    ) if n) <= 1 for d in designs)
