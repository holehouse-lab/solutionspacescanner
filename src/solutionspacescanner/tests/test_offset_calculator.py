"""
Tests for offset_calculator.py: W_solv^max and the percentage-mode offset search.
"""

import math
import random

import pytest

from solutionspacescanner import configs, io_functions, offset_calculator
from solutionspacescanner.sssexception import SSSException

# every residue plus the peptide backbone, as used in cli_tests.sh
ALL_RESIDUE_STRING = "ALA_CYS_ASP_GLU_PHE_HIS_ILE_LYS_LEU_MET_ASN_PRO_GLN_ARG_SER_THR_VAL_TRP_TYR_PEP-BB"

# fragment of p53 used throughout the original command-line tests (contains no histidine)
P53_FRAGMENT = "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP"

# the p53 fragment followed by one of every amino acid (contains one histidine)
P53_FRAGMENT_PLUS_ALL = P53_FRAGMENT + "ACDEFGHIKLMNPQRSTVWY"

RESOLUTION_KCAL_PER_MOL = configs.W_SOLV_MAX_OFFSET_RESOLUTION

# tolerance for comparing offsets built up by repeatedly adding the grid step
OFFSET_TOLERANCE_KCAL_PER_MOL = 1e-9

# Offsets (kcal/mol) found by sss v0.1.4 for sequences without histidine, which
# the bug fixes in the next release shouldn't change. Each entry is
# (residue string, --proline-pep, sequence, target phi (%), expected offset).
REFERENCE_OFFSETS_V0_1_4 = [
    (ALL_RESIDUE_STRING, False, P53_FRAGMENT, 2.0, -0.455),
    (ALL_RESIDUE_STRING, False, P53_FRAGMENT, -2.0, 0.455),
    (ALL_RESIDUE_STRING, True, P53_FRAGMENT, -2.0, 0.430),
    ("ALA_LEU_PEP-BB", False, P53_FRAGMENT, 5.0, -2.595),
    ("ALA_LEU_PEP-BB", True, P53_FRAGMENT, -7.5, 3.460),
    ("ALA", False, P53_FRAGMENT_PLUS_ALL, 0.01, -0.130),
    ("PRO", False, "PPPPPPPPPP", 1.0, -0.020),
]


def _backbone_correction(solvation_group: str) -> float:
    """Ratio of a residue's backbone SASA to glycine's backbone SASA."""
    return configs.SASA_MAX[solvation_group][1] / configs.SASA_MAX["GLY"][1]


def _composition(residue_string: str, sequence: str, proline_pep: bool = False) -> tuple[list[str], dict[str, int]]:
    """Parse a residue string and count the solvation groups in a sequence."""
    solvation_groups = io_functions.parse_residue_string(residue_string, proline_pep)
    return io_functions.identify_used_residues(sequence, solvation_groups)


def _phi(counts: dict[str, int], groups: list[str], offset_kcal_per_mol: float) -> float:
    """Percentage change in W_solv^max caused by applying an offset to a set of groups."""
    wt_W_solv_max = offset_calculator.get_offset_W_solv_max(counts, groups, 0)
    altered_W_solv_max = offset_calculator.get_offset_W_solv_max(counts, groups, offset_kcal_per_mol)
    return 100 * (altered_W_solv_max - wt_W_solv_max) / wt_W_solv_max


# ..........................................................................................
# W_solv^max
# ..........................................................................................


def test_W_solv_max_glycine_is_fully_exposed_backbone() -> None:
    counts = {"PEP_BB": 1}
    assert offset_calculator.get_offset_W_solv_max(counts, [], 0) == pytest.approx(configs.FOS_baseline["PEP_BB"])


def test_W_solv_max_single_residues() -> None:
    """Sidechain FOS plus the backbone FOS scaled by how exposed the backbone is."""
    alanine = {"ALA": 1, "PEP_BB": 1}
    expected_alanine = configs.FOS_baseline["ALA"] + configs.FOS_baseline["PEP_BB"] * _backbone_correction("ALA")
    assert offset_calculator.get_offset_W_solv_max(alanine, [], 0) == pytest.approx(expected_alanine, rel=1e-12)

    proline = {"PRO": 1, "PEP_PRO_BB": 1}
    expected_proline = configs.FOS_baseline["PRO"] + configs.FOS_baseline["PEP_PRO_BB"] * _backbone_correction("PRO")
    assert offset_calculator.get_offset_W_solv_max(proline, [], 0) == pytest.approx(expected_proline, rel=1e-12)


def test_W_solv_max_offsets_only_change_selected_groups() -> None:
    """An offset on ALA and PEP_BB for 'GA' shifts the alanine sidechain and both backbones."""
    _, counts = _composition("ALA_PEP-BB", "GA")
    offset_kcal_per_mol = -0.7

    expected = (
        (configs.FOS_baseline["PEP_BB"] + offset_kcal_per_mol)
        + (configs.FOS_baseline["ALA"] + offset_kcal_per_mol)
        + (configs.FOS_baseline["PEP_BB"] + offset_kcal_per_mol) * _backbone_correction("ALA")
    )
    W_solv_max = offset_calculator.get_offset_W_solv_max(counts, ["ALA", "PEP_BB"], offset_kcal_per_mol)
    assert W_solv_max == pytest.approx(expected, rel=1e-12)

    # with nothing selected the offset does nothing
    unchanged = offset_calculator.get_offset_W_solv_max(counts, [], offset_kcal_per_mol)
    assert unchanged == pytest.approx(offset_calculator.get_offset_W_solv_max(counts, [], 0), rel=1e-12)


def test_W_solv_max_handles_polyproline() -> None:
    """A sequence with no PEP_BB groups at all (fixed in 0.1.4) should still work."""
    groups, counts = _composition("PRO", "PPPPP")
    assert "PEP_BB" not in counts
    expected = 5 * (configs.FOS_baseline["PRO"] + configs.FOS_baseline["PEP_PRO_BB"] * _backbone_correction("PRO"))
    assert offset_calculator.get_offset_W_solv_max(counts, groups, 0) == pytest.approx(expected, rel=1e-12)


def test_W_solv_max_is_linear_in_offset() -> None:
    """phi is linear in the offset, which is what the grid search relies on."""
    rng = random.Random(1234)
    sequence = "".join(rng.choices(configs.AAs, k=200))
    groups, counts = _composition("ALA_GLU_LYS_PEP-BB", sequence)

    W_0 = offset_calculator.get_offset_W_solv_max(counts, groups, 0.0)
    W_1 = offset_calculator.get_offset_W_solv_max(counts, groups, 0.3)
    W_2 = offset_calculator.get_offset_W_solv_max(counts, groups, 0.6)
    assert (W_2 - W_0) == pytest.approx(2 * (W_1 - W_0), rel=1e-9)


def test_W_solv_max_uniform_dictionary_matches_single_offset() -> None:
    """A dictionary giving every group the same offset matches passing that offset directly."""
    groups, counts = _composition("all", P53_FRAGMENT_PLUS_ALL)
    uniform_offsets = {solvation_group: 0.25 for solvation_group in configs.FOS_baseline}

    from_dictionary = offset_calculator.get_offset_W_solv_max(counts, groups, uniform_offsets)
    from_value = offset_calculator.get_offset_W_solv_max(counts, groups, 0.25)
    assert from_dictionary == pytest.approx(from_value, rel=1e-12)


# ..........................................................................................
# percentage mode
# ..........................................................................................


@pytest.mark.parametrize(
    "residue_string, proline_pep, sequence, target_phi, expected_offset", REFERENCE_OFFSETS_V0_1_4
)
def test_percentage_offsets_match_v0_1_4(
    residue_string: str, proline_pep: bool, sequence: str, target_phi: float, expected_offset: float
) -> None:
    groups, counts = _composition(residue_string, sequence, proline_pep)
    offset = offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups)
    assert offset == pytest.approx(expected_offset, abs=OFFSET_TOLERANCE_KCAL_PER_MOL)


@pytest.mark.parametrize("target_phi", [0.3, 1.0, 2.5, 7.0, -0.3, -4.0])
def test_percentage_offset_is_closest_grid_point(target_phi: float) -> None:
    """The offset should be on the 0.005 kcal/mol grid, and no neighbouring grid point gets closer."""
    groups, counts = _composition("ALA_LEU_GLU_PEP-BB", P53_FRAGMENT_PLUS_ALL)
    offset = offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups)

    steps = offset / RESOLUTION_KCAL_PER_MOL
    assert steps == pytest.approx(round(steps), abs=1e-6)

    error = abs(_phi(counts, groups, offset) - target_phi)
    for neighbour in [offset - RESOLUTION_KCAL_PER_MOL, offset + RESOLUTION_KCAL_PER_MOL]:
        assert error <= abs(_phi(counts, groups, neighbour) - target_phi) + 1e-12


@pytest.mark.parametrize("target_phi", [0.5, 3.0, 12.0])
def test_percentage_offset_is_antisymmetric(target_phi: float) -> None:
    groups, counts = _composition(ALL_RESIDUE_STRING, P53_FRAGMENT, proline_pep=True)
    positive = offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups)
    negative = offset_calculator.get_delta_percentage_W_solvmax(-target_phi, counts, groups)
    assert negative == pytest.approx(-positive, abs=OFFSET_TOLERANCE_KCAL_PER_MOL)


def test_percentage_zero_target_needs_no_offset() -> None:
    groups, counts = _composition("ALA", P53_FRAGMENT)
    assert offset_calculator.get_delta_percentage_W_solvmax(0, counts, groups) == 0


@pytest.mark.parametrize(
    "fraction_of_one_step, expected_steps",
    [
        # a target this far below one step is closer to zero than to one step
        (0.2, 0),
        # the search used to crash (IndexError) for targets that took zero or one steps to reach
        (0.8, 1),
        (1.2, 1),
        (1.8, 2),
    ],
)
def test_percentage_small_targets(
    fraction_of_one_step: float, expected_steps: int, capsys: pytest.CaptureFixture[str]
) -> None:
    """Targets on the order of a single grid step pick the nearest grid point instead of crashing."""
    groups, counts = _composition("all", P53_FRAGMENT_PLUS_ALL)
    phi_of_one_step = _phi(counts, groups, -RESOLUTION_KCAL_PER_MOL)

    # throw away anything printed while setting up
    capsys.readouterr()

    for sign in [1, -1]:
        target_phi = sign * fraction_of_one_step * phi_of_one_step
        offset = offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups)
        assert offset == pytest.approx(
            -sign * expected_steps * RESOLUTION_KCAL_PER_MOL, abs=OFFSET_TOLERANCE_KCAL_PER_MOL
        )

        output = capsys.readouterr().out
        if expected_steps == 0:
            # a zero offset is flagged loudly, and is never a negative zero
            assert "[WARNING]" in output
            assert math.copysign(1.0, offset) == 1.0
        else:
            assert "[WARNING]" not in output


@pytest.mark.parametrize("target_phi", [2.0, -2.0])
def test_percentage_printed_phi_has_correct_sign(target_phi: float, capsys: pytest.CaptureFixture[str]) -> None:
    """The summary line used to print a positive phi for negative targets."""
    groups, counts = _composition(ALL_RESIDUE_STRING, P53_FRAGMENT)
    offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups)

    summary = [line for line in capsys.readouterr().out.splitlines() if line.startswith("Offset of")]
    assert len(summary) == 1
    printed_phi = float(summary[0].split("gives a percent of")[1].split()[0])
    assert math.copysign(1.0, printed_phi) == math.copysign(1.0, target_phi)
    assert printed_phi == pytest.approx(target_phi, abs=0.05)


def test_percentage_fails_loudly_if_phi_moves_the_wrong_way(monkeypatch: pytest.MonkeyPatch) -> None:
    """
    If W_solv^max were positive the search would never finish, so it should
    raise instead. No real sequence does this, so fake it by making the FOS
    values positive.
    """
    monkeypatch.setitem(configs.FOS_baseline, "ALA", 50.0)
    monkeypatch.setitem(configs.FOS_baseline, "PEP_BB", 50.0)
    groups, counts = _composition("ALA", "AAAA")

    with pytest.raises(SSSException):
        offset_calculator.get_delta_percentage_W_solvmax(2.0, counts, groups)
