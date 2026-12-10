from __future__ import annotations

from tnfa_minibinder.runs import (
    CROSS_RUN_INCOMPARABLE,
    comparison_markdown,
    distribution_moved,
    summarise_all,
    summarise_run,
)


def test_summaries_cover_every_run(designs, config):
    summaries = summarise_all(designs, config["filters"]["prespecified_bar"])
    assert [s.run for s in summaries] == ["run1", "run2", "run3"]
    assert [s.n_designs for s in summaries] == [40, 40, 80]
    assert [s.n_backbones for s in summaries] == [10, 10, 20]


def test_best_values_reproduce_the_reported_table(designs, config):
    summaries = {
        s.run: s
        for s in summarise_all(designs, config["filters"]["prespecified_bar"])
    }
    assert round(summaries["run1"].best["i_pae"], 2) == 18.49
    assert round(summaries["run2"].best["i_pae"], 2) == 24.79
    assert round(summaries["run3"].best["i_pae"], 2) == 15.99
    assert round(summaries["run1"].best["i_ptm"], 3) == 0.401
    assert round(summaries["run2"].best["i_ptm"], 3) == 0.165
    assert round(summaries["run3"].best["i_ptm"], 3) == 0.520
    assert round(summaries["run1"].best["rmsd"], 2) == 1.60
    assert round(summaries["run1"].best["plddt"], 3) == 0.792
    assert round(summaries["run3"].best["plddt"], 3) == 0.802


def test_medians_reproduce_the_reported_table(designs, config):
    summaries = {
        s.run: s
        for s in summarise_all(designs, config["filters"]["prespecified_bar"])
    }
    assert round(summaries["run2"].median["i_pae"], 2) == 27.40
    assert round(summaries["run3"].median["i_pae"], 2) == 27.04


def test_best_is_direction_aware(designs, config):
    for summary in summarise_all(designs, config["filters"]["prespecified_bar"]):
        run_designs = [d for d in designs if d["run"] == summary.run]
        assert summary.best["i_pae"] == min(d["i_pae"] for d in run_designs)
        assert summary.best["rmsd"] == min(d["rmsd"] for d in run_designs)
        assert summary.best["i_ptm"] == max(d["i_ptm"] for d in run_designs)
        assert summary.best["plddt"] == max(d["plddt"] for d in run_designs)


def test_the_distribution_did_not_move(designs, config):
    summaries = summarise_all(designs, config["filters"]["prespecified_bar"])
    assert not distribution_moved(summaries, "i_pae")
    best_improvement = summaries[0].best["i_pae"] - summaries[-1].best["i_pae"]
    assert best_improvement > 2.0, "the best did improve"


def test_pass_rate_is_computed_over_all_designs(designs, config):
    for summary in summarise_all(designs, config["filters"]["prespecified_bar"]):
        assert summary.pass_rate == 0.0
        assert summary.n_meeting_bar == 0


def test_distribution_moved_handles_thin_input():
    assert not distribution_moved([])
    single = summarise_run("only", [{"i_pae": 1.0, "i_ptm": 0.5, "rmsd": 1.0, "plddt": 0.9}])
    assert not distribution_moved([single])


def test_entropy_medians_come_through_the_committed_columns(designs, config):
    summaries = {
        s.run: s
        for s in summarise_all(designs, config["filters"]["prespecified_bar"])
    }
    assert round(summaries["run1"].median["entropy_bits"], 2) == 2.41
    assert round(summaries["run3"].median["entropy_bits"], 2) == 2.76
    assert round(summaries["run2"].median["top2_fraction"], 3) == 0.637
    assert round(summaries["run3"].median["top2_fraction"], 3) == 0.559


def test_confounded_runs_are_reported(designs, config):
    confounds = {
        run: tuple(spec.get("confounded_variables", ()))
        for run, spec in config["generation"]["runs"].items()
    }
    summaries = summarise_all(
        designs, config["filters"]["prespecified_bar"], confounds=confounds
    )
    run3 = next(s for s in summaries if s.run == "run3")
    assert len(run3.confounded_with) == 2
    table = comparison_markdown(summaries)
    assert "cannot attribute the cause" in table


def test_comparison_names_the_incomparable_metric(designs, config):
    summaries = summarise_all(designs, config["filters"]["prespecified_bar"])
    table = comparison_markdown(summaries)
    assert "target_contacts" in CROSS_RUN_INCOMPARABLE
    assert "target_contacts" in table
    assert "did not move" in table


def test_comparison_markdown_handles_no_runs():
    assert "No runs" in comparison_markdown([])


def test_rebuildability_improved_only_at_the_low_dose(designs):
    import statistics

    by_run = {run: [d["rmsd"] for d in designs if d["run"] == run]
              for run in ("run1", "run2", "run3")}
    medians = {run: round(statistics.median(v), 2) for run, v in by_run.items()}
    assert medians == {"run1": 23.89, "run2": 24.12, "run3": 16.47}

    unrebuilt = {run: round(sum(x > 30 for x in v) / len(v), 2)
                 for run, v in by_run.items()}
    assert unrebuilt == {"run1": 0.38, "run2": 0.30, "run3": 0.10}


def test_median_ipae_did_not_move_against_the_unguided_baseline(designs, config):
    summaries = {s.run: s for s in
                 summarise_all(designs, config["filters"]["prespecified_bar"])}
    assert [round(summaries[r].median["i_pae"], 2) for r in ("run1", "run2", "run3")] \
        == [26.86, 27.40, 27.04]
