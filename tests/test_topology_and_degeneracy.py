from __future__ import annotations

import math

from tnfa_minibinder.degeneracy import (
    MAX_ENTROPY_BITS,
    NATURAL_GLOBULAR_ENTROPY_BITS,
    alanine_fraction,
    composition,
    shannon_entropy_bits,
    top_n_fraction,
)
from tnfa_minibinder.topology import (
    HELIX_I_TO_I4_A,
    chain_breaks,
    describe,
    end_to_end_a,
    expected_rg_a,
    helical_segments,
    helix_fraction,
    ideal_rod_length_a,
    radius_of_gyration_a,
)


def ideal_helix(n: int, start: tuple[float, float, float] = (0.0, 0.0, 0.0)):
    """Use a 100° turn, 1.5 Å rise and 2.3 Å radius."""
    coords = []
    for i in range(n):
        angle = math.radians(100.0 * i)
        coords.append(
            (
                start[0] + 2.3 * math.cos(angle),
                start[1] + 2.3 * math.sin(angle),
                start[2] + 1.5 * i,
            )
        )
    return coords


def three_helix_bundle(per_helix: int = 18):
    """Three antiparallel helices, offset so the whole thing is compact."""
    coords = []
    for index, (x, y, flip) in enumerate(((0.0, 0.0, 1), (10.0, 0.0, -1), (5.0, 9.0, 1))):
        helix = ideal_helix(per_helix, (x, y, 0.0))
        if flip < 0:
            helix = [(cx, cy, -cz + per_helix * 1.5) for cx, cy, cz in helix]
        coords.extend(helix)
        if index < 2:
            coords.extend([])
    return coords


def test_an_ideal_helix_is_recognised_as_helical():
    coords = ideal_helix(30)
    assert helix_fraction(coords) > 0.8


def test_an_ideal_helix_has_the_expected_i_to_i4_spacing():
    coords = ideal_helix(30)
    observed = math.dist(coords[0], coords[4])
    assert abs(observed - HELIX_I_TO_I4_A) < 1.3


def test_an_ideal_helix_has_no_chain_breaks():
    assert chain_breaks(ideal_helix(30)) == 0


def test_a_single_helix_is_one_segment():
    assert helical_segments(ideal_helix(40)) == 1


def test_a_single_helix_reads_as_extended():
    geometry = describe(ideal_helix(58))
    assert geometry.n_segments <= 1
    assert geometry.end_to_end_ratio > 0.85
    assert geometry.is_single_helix


def test_a_bundle_is_not_flagged_as_a_single_helix():
    geometry = describe(three_helix_bundle())
    assert geometry.n_segments >= 2
    assert not geometry.is_single_helix
    assert geometry.helix_fraction > 0.5, "a bundle is still largely helical"


def test_a_bundle_is_more_compact_than_a_rod():
    rod = describe(ideal_helix(54))
    bundle = describe(three_helix_bundle(18))
    assert bundle.rg_ratio < rod.rg_ratio
    assert bundle.end_to_end_ratio < rod.end_to_end_ratio


def test_expected_rg_matches_the_quoted_window():
    assert round(expected_rg_a(85), 1) == 11.9
    assert round(expected_rg_a(55), 2) == 10.09
    assert round(expected_rg_a(60), 1) == 10.4
    assert expected_rg_a(85) < 15.0, "the whole window is below the default floor"


def test_ideal_rod_reproduces_the_reported_reference():
    assert round(ideal_rod_length_a(58)) == 93


def test_end_to_end_and_rg_on_degenerate_input():
    assert end_to_end_a([]) == 0.0
    assert end_to_end_a([(0.0, 0.0, 0.0)]) == 0.0
    assert radius_of_gyration_a([]) == 0.0


def test_a_chain_break_is_detected():
    coords = ideal_helix(10) + ideal_helix(10, (50.0, 50.0, 50.0))
    assert chain_breaks(coords) >= 1


def test_entropy_is_zero_for_a_single_residue_type():
    assert shannon_entropy_bits("AAAAAAAA") == 0.0


def test_entropy_is_maximal_for_a_uniform_alphabet():
    uniform = "ACDEFGHIKLMNPQRSTVWY"
    assert abs(shannon_entropy_bits(uniform) - MAX_ENTROPY_BITS) < 1e-9


def test_entropy_sees_both_tails_of_degeneracy():
    poly_ala = "A" * 60
    poly_charged = "SEEERREAERREEERRRERE" * 3
    assert alanine_fraction(poly_ala) > 0.9
    assert alanine_fraction(poly_charged) < 0.1, "the other tail hides from it"
    assert shannon_entropy_bits(poly_charged) < NATURAL_GLOBULAR_ENTROPY_BITS
    assert shannon_entropy_bits(poly_ala) < shannon_entropy_bits(poly_charged)


def test_entropy_is_blind_to_order():
    import random

    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    shuffled = "".join(random.sample(seq, len(seq)))
    assert abs(shannon_entropy_bits(seq) - shannon_entropy_bits(shuffled)) < 1e-9


def test_top_n_fraction():
    assert top_n_fraction("AABB", 2) == 1.0
    assert top_n_fraction("AAAB", 1) == 0.75


def test_composition_sums_to_one():
    assert abs(sum(composition("ACDEACDE").values()) - 1.0) < 1e-9


def test_empty_sequences_return_zero():
    for fn in (shannon_entropy_bits, alanine_fraction):
        assert fn("") == 0.0
    assert top_n_fraction("", 2) == 0.0
    assert composition("") == {}


def test_committed_entropy_reproduces_the_reported_medians(designs):
    import statistics

    expected = {"run1": 2.41, "run2": 2.43, "run3": 2.76}
    for run, want in expected.items():
        values = [d["entropy_bits"] for d in designs if d["run"] == run]
        assert round(statistics.median(values), 2) == want


def test_every_campaign_design_is_degenerate(designs):
    assert all(d["entropy_bits"] < NATURAL_GLOBULAR_ENTROPY_BITS for d in designs)
