from __future__ import annotations

import pytest

from tnfa_minibinder.conservation import (
    load_ortholog_table,
    read_fasta,
    whole_chain_identity,
)
from tnfa_minibinder.constants import (
    HOTSPOTS,
    MOUSE_DELETION,
    RECEPTOR_SITE_STRETCH,
    TNFR2_GROUP_32,
    TNFR2_GROUP_86,
)
from tnfa_minibinder.epitope import (
    find_hotspot_sets,
    groups_of,
    load_distances,
    load_residues,
)

CHAINS = {
    33: "A", 67: "A", 110: "A", 112: "B",
    85: "C", 86: "C", 87: "C", 88: "C", 89: "C", 92: "C", 79: "C",
    141: "A", 143: "C", 144: "C", 145: "C", 146: "C",
}


@pytest.fixture(scope="module")
def table(request):
    root = request.config.rootpath
    return load_ortholog_table(root / "data/analysis/residue_table.tsv")


@pytest.fixture(scope="module")
def residues(request, table):
    root = request.config.rootpath
    return load_residues(root / "data/analysis/residue_table.tsv", table)


@pytest.fixture(scope="module")
def distances(request):
    root = request.config.rootpath
    return load_distances(root / "data/analysis/hotspot_distances.tsv")


def test_whole_chain_identity_matches_the_reported_figure():
    identical, aligned, fraction = whole_chain_identity()
    assert (identical, aligned) == (119, 148)
    assert round(100 * fraction, 1) == 80.4


def test_the_human_reference_sequence_is_157_residues(root):
    sequence = read_fasta(root / "data/targets/tnfa_human_1tnf.fasta")
    assert len(sequence) == 157
    assert sequence.startswith("VRSSS")
    assert sequence.endswith("GIIAL")


def test_every_hotspot_is_conserved(table):
    for label in HOTSPOTS:
        assert table.is_conserved(int(label[1:])), f"{label} is not conserved"


def test_the_excluded_residues_are_excluded_for_the_stated_reason(table, residues):
    by_resnum = {r.resnum: r for r in residues}
    assert table.get(89).mouse == "E", "T89 is excluded on mouse divergence"
    assert table.get(140).mouse == "K", "D140 is a charge reversal"
    assert table.get(73).deleted_in_mouse, "H73 is a mouse deletion"
    assert not by_resnum[84].exposed(60.0), "A84 is excluded on burial"
    assert not by_resnum[141].exposed(60.0), "Y141 is excluded on burial"


def test_mouse_deletion_is_recorded_as_such(table):
    position = table.get(MOUSE_DELETION)
    assert position.deleted_in_mouse
    assert position.identical is False


def test_unrecorded_is_not_divergent(table):
    """R31 and R32 have no recorded comparison."""
    for resnum in (31, 32):
        position = table.get(resnum)
        assert position.identical is None
        assert not position.recorded
    divergent = {p.resnum for p in table.divergent(1, 157)}
    assert 31 not in divergent and 32 not in divergent
    unrecorded = {p.resnum for p in table.unrecorded(1, 157)}
    assert {31, 32} <= unrecorded


def test_the_receptor_stretch_conservation_pattern(table):
    for resnum in (84, 86, 87, 88):
        assert table.is_conserved(resnum)
    assert table.get(85).mouse == "I"
    assert table.get(89).mouse == "E"


def test_exposure_is_read_on_the_targeted_chain(residues):
    y87 = {r.resnum: r for r in residues}[87]
    assert y87.exposure == (45.0, 78.0, 92.0)
    assert y87.exposure_on("C") == 92.0
    assert y87.exposure_on("A") == 45.0
    assert y87.exposed(60.0, "C")
    assert not y87.exposed(60.0, "A")
    assert y87.min_exposure == 45.0, "the conservative view is still available"
    assert not y87.exposed(60.0), "and still governs when no chain is given"


def test_the_reported_hotspot_exposures_reproduce(residues, config):
    by_resnum = {r.resnum: r for r in residues}
    for label, expected in config["hotspots"]["exposure_percent"].items():
        chain, resnum = label[0], int(label[1:])
        assert by_resnum[resnum].exposure_on(chain) == expected, label


def test_an_unmeasured_residue_is_not_treated_as_exposed(residues):
    by_resnum = {r.resnum: r for r in residues}
    assert by_resnum[31].min_exposure is None
    assert by_resnum[31].exposure_on("A") is None
    assert not by_resnum[31].exposed(0.0)
    assert not by_resnum[31].exposed(0.0, "A")


def test_group_membership(residues):
    assert groups_of(33) == "32"
    assert groups_of(87) == "86"
    assert groups_of(67) is None
    for resnum in TNFR2_GROUP_32:
        assert groups_of(resnum) == "32"
    for resnum in TNFR2_GROUP_86:
        assert groups_of(resnum) == "86"


def test_no_fab_contacts_the_receptor_stretch(residues):
    by_resnum = {r.resnum: r for r in residues}
    for resnum in RECEPTOR_SITE_STRETCH:
        residue = by_resnum.get(resnum)
        if residue is not None:
            assert residue.fab == "none", f"{resnum} should not be a Fab contact"


def test_the_decisive_pairing_distance(distances):
    assert distances[frozenset({"A33", "C87"})] == 13.5
    assert distances[frozenset({"A33", "B87"})] == 45.2


def test_the_campaign_set_passes_every_constraint(residues, distances):
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    passing = [hs for hs, fails in ranked if not fails]
    assert any(set(hs.labels) == set(HOTSPOTS) for hs in passing)


def test_the_antibody_set_fails_the_footprint_constraint(residues, distances):
    ranked = find_hotspot_sets(
        residues, distances, CHAINS, set_size=3, require_junction=False
    )
    target = {"A67", "A110", "B112"}
    match = next((f for hs, f in ranked if set(hs.labels) == target), None)
    assert match is not None
    assert "in_receptor_footprint" in match
    assert "conserved_in_mouse" not in match
    assert "mutually_reachable" not in match


def test_a_combined_set_fails_on_geometry(residues, distances):
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    target = {"A67", "A110", "C87", "C88"}
    match = next((f for hs, f in ranked if set(hs.labels) == target), None)
    assert match is not None
    assert "mutually_reachable" in match


def test_an_unmeasured_span_does_not_pass_by_default(residues, distances):
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    unmeasured = [(hs, f) for hs, f in ranked if hs.max_span_a is None]
    assert unmeasured, "expected some sets to have unmeasured pairs"
    for _, fails in unmeasured:
        assert "mutually_reachable" in fails


def test_a_single_chain_set_fails_the_junction_constraint(residues, distances):
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    target = {"C85", "C86", "C87", "C88"}
    match = next((f for hs, f in ranked if set(hs.labels) == target), None)
    assert match is not None
    assert "spans_protomer_junction" in match


def test_passing_sets_sort_first(residues, distances):
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    failures = [len(f) for _, f in ranked]
    assert failures == sorted(failures)


def test_the_campaign_set_rests_on_a_patch_bound(residues, distances):
    """A33-C86 and A33-C88 lack direct pairwise measurements."""
    ranked = find_hotspot_sets(residues, distances, CHAINS, set_size=4)
    campaign = next(hs for hs, _ in ranked if set(hs.labels) == set(HOTSPOTS))
    assert campaign.span_is_bounded
    assert campaign.max_span_a == 13.5
    assert frozenset({"A33", "C86"}) not in distances
    assert frozenset({"A33", "C88"}) not in distances


def test_a_set_with_no_bound_and_no_measurement_still_fails(residues, distances):
    stripped = {
        k: v for k, v in distances.items() if "C85-88" not in {next(iter(k)), *k}
    }
    ranked = find_hotspot_sets(residues, stripped, CHAINS, set_size=4)
    campaign = next(hs for hs, f in ranked if set(hs.labels) == set(HOTSPOTS))
    assert campaign.max_span_a is None
    fails = next(f for hs, f in ranked if set(hs.labels) == set(HOTSPOTS))
    assert "mutually_reachable" in fails
