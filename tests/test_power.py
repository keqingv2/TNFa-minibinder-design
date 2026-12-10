from __future__ import annotations

import pytest

from tnfa_minibinder import power
from tnfa_minibinder.constants import BACKBONES_GENERATED, DESIGNS_GENERATED


def test_rule_of_three():
    assert power.rule_of_three_bound(160) == 0.01875
    assert power.rule_of_three_bound(40) == 0.075
    assert round(100 * power.rule_of_three_bound(160), 1) == 1.9
    assert round(100 * power.rule_of_three_bound(40), 1) == 7.5


def test_rule_of_three_is_capped_and_defined_at_zero():
    assert power.rule_of_three_bound(0) == 1.0
    assert power.rule_of_three_bound(1) == 1.0


def test_probability_of_zero_reproduces_the_quoted_table():
    expected = {0.001: 85, 0.005: 45, 0.01: 20, 0.02: 4}
    for rate, percent in expected.items():
        assert round(100 * power.probability_of_zero(rate, 160)) == percent


def test_designs_needed_reproduces_the_quoted_table():
    assert power.designs_for_detection(0.01) == pytest.approx(299, abs=2)
    assert power.designs_for_detection(0.005) == pytest.approx(598, abs=3)
    assert power.designs_for_detection(0.001) == pytest.approx(2995, abs=5)


def test_designs_needed_rises_as_the_rate_falls():
    assert (
        power.designs_for_detection(0.1)
        < power.designs_for_detection(0.01)
        < power.designs_for_detection(0.001)
    )


def test_effective_n_uses_backbones():
    assert power.effective_n(160, 40) == 40
    assert power.effective_n(160, 0) == 160


def test_the_backbone_level_correlation_is_the_higher_one():
    assert power.BACKBONE_LEVEL_CORRELATION > power.SEQUENCE_LEVEL_CORRELATION


def test_the_campaigns_null_is_uninformative():
    report = power.assess(DESIGNS_GENERATED, BACKBONES_GENERATED, 0, 0.001)
    assert report.honest_bound == report.bound_on_backbones
    assert round(100 * report.honest_bound, 1) == 7.5
    assert not report.is_informative


def test_a_large_enough_run_would_be_informative():
    report = power.assess(5000, 1250, 0, 0.001)
    assert report.is_informative


def test_a_run_with_passes_is_informative_whatever_its_size():
    report = power.assess(40, 10, 1, 0.001)
    assert report.is_informative


def test_the_honest_bound_is_the_looser_one():
    report = power.assess(160, 40, 0, 0.001)
    assert report.bound_on_backbones > report.bound_on_sequences


def test_rate_bounds_are_validated():
    with pytest.raises(ValueError):
        power.probability_of_zero(1.5, 10)
    with pytest.raises(ValueError):
        power.designs_for_detection(0.0)
    with pytest.raises(ValueError):
        power.designs_for_detection(1.0)
    with pytest.raises(ValueError):
        power.designs_for_detection(0.01, confidence=1.0)


def test_config_power_figures_match_the_code(config):
    cfg = config["power"]
    assert round(cfg["bound_on_40_backbones"], 4) == round(
        power.rule_of_three_bound(40), 4
    )
    assert round(cfg["bound_on_160_sequences"], 3) == round(
        power.rule_of_three_bound(160), 3
    )
    rate = cfg["smallest_detectable_rate"]
    assert round(cfg["probability_of_zero_at_target_rate"], 2) == round(
        power.probability_of_zero(rate, 160), 2
    )
    assert abs(cfg["designs_needed_at_target_rate"]
               - power.designs_for_detection(rate)) <= 10


def test_no_positive_control_was_run(config):
    assert config["power"]["positive_control_run"] is False
