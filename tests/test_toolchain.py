from __future__ import annotations

import json

from tnfa_minibinder.toolchain import (
    TOOLS,
    check_availability,
    load_lockfile,
    write_lockfile,
)


def test_every_tool_declares_a_repo_and_version():
    assert TOOLS
    for tool in TOOLS:
        assert tool.repo.startswith("http")
        assert tool.version
        assert tool.role


def test_tool_keys_are_unique():
    keys = [t.key for t in TOOLS]
    assert len(keys) == len(set(keys))


def test_the_pipeline_tools_are_required_and_the_rest_optional():
    required = {t.key for t in TOOLS if not t.optional}
    assert {"rfdiffusion", "proteinmpnn", "alphafold2_initial_guess"} <= required
    optional = {t.key for t in TOOLS if t.optional}
    assert {"boltzgen", "propka"} <= optional


def test_version_traps_are_recorded():
    notes = {t.key: t.note for t in TOOLS}
    assert "RFdiffusion-3" in notes["rfdiffusion"]
    assert "Boltz-2" in notes["boltzgen"]
    assert "deviation" in notes["alphafold2_initial_guess"].lower()


def test_availability_reports_three_states(tmp_path):
    report = check_availability(tmp_path / "absent.lock.json")
    assert set(report) == {t.key for t in TOOLS}
    for info in report.values():
        assert info["state"] in {"available", "unknown", "missing"}
        assert info["available"] == (info["state"] == "available")
        assert info["detail"]


def test_an_unprobeable_checkout_is_unknown_not_missing(tmp_path):
    report = check_availability(tmp_path / "absent.lock.json")
    assert report["proteinmpnn"]["state"] == "unknown"


def test_a_pinned_commit_counts_as_available(tmp_path):
    lockfile = tmp_path / "toolchain.lock.json"
    lockfile.write_text(
        json.dumps({"tools": {"proteinmpnn": {"resolved_commit": "a" * 40}}})
    )
    report = check_availability(lockfile)
    assert report["proteinmpnn"]["state"] == "available"
    assert "pinned at" in report["proteinmpnn"]["detail"]


def test_a_corrupt_lockfile_does_not_crash_the_check(tmp_path):
    lockfile = tmp_path / "toolchain.lock.json"
    lockfile.write_text("{not json")
    report = check_availability(lockfile)
    assert report["proteinmpnn"]["state"] == "unknown"


def test_lockfile_records_a_null_for_an_absent_tool(tmp_path):
    path = write_lockfile(tmp_path / "nothing-here", tmp_path / "lock.json")
    entries = load_lockfile(path)["tools"]
    assert set(entries) == {t.key for t in TOOLS}
    assert all(entry["resolved_commit"] is None for entry in entries.values())


def test_lockfile_round_trips(tmp_path):
    path = write_lockfile(None, tmp_path / "lock.json")
    assert load_lockfile(path)["tools"]["rfdiffusion"]["version"] == "v1.1.0"
