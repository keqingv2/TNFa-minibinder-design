from __future__ import annotations

import pytest

from tnfa_minibinder.constants import VERIFIER_SUBSTITUTION
from tnfa_minibinder.stages import (
    StageError,
    build_contig,
    build_potentials,
    expected_crop_summary,
    prepare_target,
)
from tnfa_minibinder.structure import (
    census,
    chain_sequence,
    find_binder_chain,
    read_pdb,
    verifier_sequence,
)

ATOM = (
    "ATOM  {serial:>5}  CA  {resname} {chain}{resnum:>4}    "
    "{x:>8.3f}{y:>8.3f}{z:>8.3f}  1.00  0.00           C"
)


def write_pdb(path, atoms):
    """Each atom is a (chain, resnum, resname, x, y, z) tuple."""
    lines = [
        ATOM.format(
            serial=i + 1, resname=resname, chain=chain, resnum=resnum, x=x, y=y, z=z
        )
        for i, (chain, resnum, resname, x, y, z) in enumerate(atoms)
    ]
    path.write_text("\n".join(lines) + "\nEND\n")
    return path


def clean_target(tmp_path, lo=6, hi=157):
    atoms = []
    for chain in ("A", "C"):
        offset = 0.0 if chain == "A" else 100.0
        for resnum in range(lo, hi + 1):
            atoms.append((chain, resnum, "ALA", offset + resnum * 1.0, 0.0, 0.0))
    return write_pdb(tmp_path / "clean.pdb", atoms)


def test_read_pdb_parses_atoms(tmp_path):
    path = write_pdb(tmp_path / "t.pdb", [("A", 1, "ALA", 1.0, 2.0, 3.0)])
    atoms = read_pdb(path)
    assert len(atoms) == 1
    assert atoms[0].chain == "A"
    assert atoms[0].resnum == 1
    assert atoms[0].coord == (1.0, 2.0, 3.0)


def test_census_of_a_clean_crop(tmp_path):
    inventory = census(clean_target(tmp_path))
    assert inventory.chain_ids == ["A", "C"]
    assert inventory.n_residues == 304
    for chain in inventory.chains.values():
        assert chain.n_residues == 152
        assert chain.residue_range == (6, 157)
        assert not chain.has_overlaid_copies
    assert inventory.problems() == []


def test_census_accepts_the_expected_shape(tmp_path):
    inventory = census(clean_target(tmp_path))
    assert inventory.expect(("A", "C"), (6, 157), 152) == []


def test_census_detects_overlaid_copies(tmp_path):
    atoms = []
    for copy in range(3):
        for resnum in range(6, 20):
            atoms.append(("A", resnum, "ALA", resnum * 1.0, 0.0, 0.0))
        assert copy >= 0
    path = write_pdb(tmp_path / "overlaid.pdb", atoms)
    inventory = census(path)
    assert inventory.chains["A"].has_overlaid_copies
    assert inventory.chains["A"].n_duplicate_ca > 0
    problems = inventory.problems()
    assert any("overlaid copies" in p for p in problems)
    assert any("duplicated" in p for p in problems)


def test_census_detects_identity_conflicts(tmp_path):
    atoms = [
        ("A", 143, "LEU", 0.0, 0.0, 0.0),
        ("A", 143, "ASP", 1.0, 0.0, 0.0),
    ]
    inventory = census(write_pdb(tmp_path / "conflict.pdb", atoms))
    assert inventory.chains["A"].identity_conflicts[143] == {"LEU", "ASP"}
    assert any("different deposits" in p for p in inventory.problems())


def test_census_detects_foreign_chains(tmp_path):
    atoms = [("A", 6, "ALA", 0.0, 0.0, 0.0), ("H", 1, "ALA", 5.0, 0.0, 0.0)]
    inventory = census(write_pdb(tmp_path / "foreign.pdb", atoms))
    problems = inventory.expect(("A", "C"), (6, 157), 152)
    assert any("unexpected chains" in p for p in problems)


def test_census_detects_a_wrong_residue_range(tmp_path):
    inventory = census(clean_target(tmp_path, lo=1, hi=157))
    problems = inventory.expect(("A", "C"), (6, 157), 152)
    assert any("residue range" in p for p in problems)


def test_census_detects_a_missing_chain(tmp_path):
    atoms = [("A", r, "ALA", r * 1.0, 0.0, 0.0) for r in range(6, 158)]
    inventory = census(write_pdb(tmp_path / "one.pdb", atoms))
    problems = inventory.expect(("A", "C"), (6, 157), 152)
    assert any("chain C is absent" in p for p in problems)


def test_find_binder_chain_ignores_the_letter(tmp_path):
    atoms = []
    for resnum in range(6, 158):
        atoms.append(("A", resnum, "ALA", resnum * 1.0, 0.0, 0.0))
    for resnum in range(1, 71):
        atoms.append(("B", resnum, "ALA", resnum * 1.0, 50.0, 0.0))
    path = write_pdb(tmp_path / "out.pdb", atoms)
    assert find_binder_chain(path, (55, 85)) == "B"


def test_find_binder_chain_raises_when_nothing_fits(tmp_path):
    atoms = [("A", r, "ALA", r * 1.0, 0.0, 0.0) for r in range(6, 158)]
    path = write_pdb(tmp_path / "none.pdb", atoms)
    with pytest.raises(ValueError, match="no chain has"):
        find_binder_chain(path, (55, 85))


def test_find_binder_chain_raises_when_ambiguous(tmp_path):
    atoms = []
    for chain, offset in (("B", 0.0), ("D", 50.0)):
        for resnum in range(1, 71):
            atoms.append((chain, resnum, "ALA", resnum * 1.0, offset, 0.0))
    path = write_pdb(tmp_path / "ambiguous.pdb", atoms)
    with pytest.raises(ValueError, match="cannot discriminate"):
        find_binder_chain(path, (55, 85))


def test_target_chains_are_excluded_from_candidates(tmp_path):
    atoms = []
    for resnum in range(1, 71):
        atoms.append(("A", resnum, "ALA", resnum * 1.0, 0.0, 0.0))
    for resnum in range(1, 61):
        atoms.append(("B", resnum, "ALA", resnum * 1.0, 50.0, 0.0))
    path = write_pdb(tmp_path / "both.pdb", atoms)
    assert find_binder_chain(path, (55, 85), target_chains=("A",)) == "B"


def test_chain_sequence_returns_numbers_alongside(tmp_path):
    atoms = [
        ("A", 6, "MET", 0.0, 0.0, 0.0),
        ("A", 7, "ALA", 1.0, 0.0, 0.0),
        ("A", 8, "LEU", 2.0, 0.0, 0.0),
    ]
    path = write_pdb(tmp_path / "seq.pdb", atoms)
    sequence, numbers = chain_sequence(path, "A")
    assert sequence == "MAL"
    assert numbers == [6, 7, 8]


def test_verifier_sequence_applies_the_documented_substitution(tmp_path):
    atoms = [
        ("A", 142, "LEU", 0.0, 0.0, 0.0),
        ("A", 143, "LEU", 1.0, 0.0, 0.0),
        ("A", 144, "PHE", 2.0, 0.0, 0.0),
    ]
    path = write_pdb(tmp_path / "conflict.pdb", atoms)
    assert verifier_sequence(path, "A", VERIFIER_SUBSTITUTION) == "LDF"


def test_verifier_sequence_refuses_an_already_corrected_file(tmp_path):
    atoms = [("A", 143, "ASP", 0.0, 0.0, 0.0)]
    path = write_pdb(tmp_path / "corrected.pdb", atoms)
    with pytest.raises(ValueError, match="already"):
        verifier_sequence(path, "A", VERIFIER_SUBSTITUTION)


def test_verifier_sequence_refuses_an_unmodelled_position(tmp_path):
    atoms = [("A", 6, "ALA", 0.0, 0.0, 0.0)]
    path = write_pdb(tmp_path / "short.pdb", atoms)
    with pytest.raises(ValueError, match="not modelled"):
        verifier_sequence(path, "A", VERIFIER_SUBSTITUTION)


def test_contig_is_assembled_from_the_config(config):
    assert build_contig(config) == "[A6-157/0 C6-157/0 55-85]"


def test_contig_follows_the_configured_range(config):
    altered = {**config, "target": {**config["target"], "modelled_range": [1, 157]}}
    assert build_contig(altered) == "[A1-157/0 C1-157/0 55-85]"


def test_potentials_carry_min_dist(config):
    assert build_potentials(config, "run1") == []
    for run in ("run2", "run3"):
        potentials = build_potentials(config, run)
        rog = next(p for p in potentials if "binder_ROG" in p)
        assert "min_dist:10" in rog


def test_potentials_refuse_a_rog_without_min_dist(config):
    runs = {**config["generation"]["runs"]}
    runs["bad"] = {
        "guiding_potentials": [{"type": "binder_ROG", "weight": 3}],
        "backbones": 1, "sequences": 1, "mpnn_temperature": 0.1,
    }
    altered = {**config, "generation": {**config["generation"], "runs": runs}}
    with pytest.raises(StageError, match="min_dist"):
        build_potentials(altered, "bad")


def test_potentials_refuse_a_rog_string_without_min_dist(config):
    runs = {**config["generation"]["runs"]}
    runs["bad"] = {
        "guiding_potentials": ["type:binder_ROG,weight:3"],
        "backbones": 1, "sequences": 1, "mpnn_temperature": 0.1,
    }
    altered = {**config, "generation": {**config["generation"], "runs": runs}}
    with pytest.raises(StageError, match="min_dist"):
        build_potentials(altered, "bad")


def test_potentials_reject_an_unknown_run(config):
    with pytest.raises(StageError, match="unknown run"):
        build_potentials(config, "run99")


def test_prepare_target_refuses_a_missing_file(config, tmp_path):
    with pytest.raises(StageError, match="00_fetch_inputs"):
        prepare_target(config, tmp_path)


def test_prepare_target_refuses_a_contaminated_crop(config, tmp_path):
    atoms = []
    for copy in range(2):
        for resnum in range(6, 158):
            atoms.append(("A", resnum, "ALA", resnum * 1.0, 0.0, 0.0))
        assert copy >= 0
    write_pdb(tmp_path / "1tnf_crop.pdb", atoms)
    with pytest.raises(StageError, match="census"):
        prepare_target(config, tmp_path)


def test_prepare_target_accepts_a_clean_crop(config, tmp_path):
    atoms = []
    for chain in ("A", "C"):
        offset = 0.0 if chain == "A" else 100.0
        for resnum in range(6, 158):
            atoms.append((chain, resnum, "ALA", offset + resnum * 1.0, 0.0, 0.0))
    write_pdb(tmp_path / "1tnf_crop.pdb", atoms)
    assert prepare_target(config, tmp_path).name == "1tnf_crop.pdb"


def test_crop_summary_states_the_verified_figures():
    summary = expected_crop_summary()
    assert "2368 atoms" in summary
    assert "304 residues" in summary
    assert "A6-157" in summary
