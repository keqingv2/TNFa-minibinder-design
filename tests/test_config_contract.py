from __future__ import annotations

import pytest

from tnfa_minibinder import constants
from tnfa_minibinder.filters import PRESPECIFIED_BAR, STAGES


def test_bar_matches_the_module_constant(config):
    assert config["filters"]["prespecified_bar"] == PRESPECIFIED_BAR


def test_bar_has_exactly_the_four_thresholds():
    assert set(PRESPECIFIED_BAR) == {
        "i_pae_max", "plddt_min", "i_ptm_min", "rmsd_max"
    }


def test_config_records_that_the_bar_was_held(config):
    assert config["results_summary"]["meeting_pass_bar"] == 0
    assert config["results_summary"]["thresholds_relaxed"] is False
    assert constants.DESIGNS_MEETING_BAR == 0
    assert constants.THRESHOLDS_RELAXED is False


def test_target_constants_match_the_config(config):
    target = config["target"]
    assert target["structure"] == constants.PDB_TARGET
    assert tuple(target["chains_used"]) == constants.TARGET_CHAINS
    assert tuple(target["modelled_range"]) == constants.MODELLED_RANGE
    assert target["residues_per_chain"] == constants.RESIDUES_PER_CHAIN
    assert target["numbering_offset_uniprot"] == constants.UNIPROT_OFFSET
    assert target["known_issue"]["position"] == constants.COORDINATE_CONFLICT["position"]


def test_hotspots_match_the_config(config):
    assert tuple(config["hotspots"]["residues"]) == constants.HOTSPOTS


def test_receptor_groups_match_the_config(config):
    evidence = config["epitope_evidence"]
    assert tuple(evidence["tnfr2_group_32"]) == constants.TNFR2_GROUP_32
    assert tuple(evidence["tnfr2_group_86"]) == constants.TNFR2_GROUP_86


def test_every_hotspot_is_in_a_receptor_group(config):
    groups = set(constants.TNFR2_GROUP_32) | set(constants.TNFR2_GROUP_86)
    for label in constants.HOTSPOTS:
        resnum = int(label[1:])
        assert resnum in groups, f"{label} is not a receptor contact"


def test_conservation_constants_match_the_config(config):
    cons = config["conservation"]
    assert cons["aligned_positions"] == constants.MOUSE_ALIGNED_POSITIONS
    assert cons["identical_positions"] == constants.MOUSE_IDENTICAL_POSITIONS
    assert cons["mouse_deletion"] == constants.MOUSE_DELETION


def test_molecule_class_is_a_schema_value(config):
    assert config["competition"]["molecule_class"] in constants.MOLECULE_CLASSES
    assert "minibinder" not in constants.MOLECULE_CLASSES


def test_binder_length_sits_inside_the_category(config):
    lo, hi = config["generation"]["binder_length_aa"]
    cat_lo, cat_hi = constants.MINIBINDER_RANGE
    assert cat_lo <= lo < hi <= cat_hi


def test_sequence_filter_window_matches_generation(config):
    gen_lo, gen_hi = config["generation"]["binder_length_aa"]
    seq = config["filters"]["sequence"]
    assert (seq["length_min"], seq["length_max"]) == (gen_lo, gen_hi)


def test_ph_is_recorded_as_not_addressed(config):
    assert constants.PH_ADDRESSED is False
    assert "ph_selectivity" in config["out_of_scope"]


def test_mouse_gate_is_off_by_default(config):
    assert config["filters"]["ortholog"]["gate_on_mouse"] is False


@pytest.mark.parametrize("builder_name", ["build_default_stack", "build_geometry_stack"])
def test_filters_declare_known_stages(config, builder_name):
    import tnfa_minibinder.filters as filters_module

    stack = getattr(filters_module, builder_name)(config)
    known = {name for name, _ in STAGES}
    for filt in stack.filters:
        assert filt.stage in known, f"{filt.name} has unknown stage {filt.stage}"


def test_every_filter_states_a_rationale(config):
    from tnfa_minibinder.filters import build_default_stack, build_geometry_stack

    for stack in (build_default_stack(config), build_geometry_stack(config)):
        for filt in stack.filters:
            assert len(filt.rationale) > 40, f"{filt.name} needs a real reason"
