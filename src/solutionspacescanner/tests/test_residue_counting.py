"""
Tests for how identify_used_residues() decomposes a sequence into solvation
groups, with a focus on histidine (which used to be counted twice).
"""

import random

import pytest

from solutionspacescanner import configs, fos_calcs, io_functions, offset_calculator
from solutionspacescanner.sssexception import SSSException

# seed for the randomly generated sequences, so failures can be reproduced
RANDOM_SEED = 20201228

# number of random sequences checked in the property-style tests
NUMBER_OF_RANDOM_SEQUENCES = 50


def _random_sequence(rng: random.Random) -> str:
    """Random sequence of 1-120 residues drawn from the 20 amino acids."""
    return "".join(rng.choices(configs.AAs, k=rng.randint(1, 120)))


@pytest.mark.parametrize(
    "groups_to_modify, expected_counts",
    [
        # histidine not being modified -> counted as HIE
        (["ALA"], {"ALA": 2, "HIE": 1, "PEP_BB": 3}),
        # exactly one histidine group -> EVERY histidine is that group, counted once
        (["HIE"], {"ALA": 2, "HIE": 1, "PEP_BB": 3}),
        (["HID"], {"ALA": 2, "HID": 1, "PEP_BB": 3}),
        (["HIP"], {"ALA": 2, "HIP": 1, "PEP_BB": 3}),
    ],
)
def test_histidine_is_counted_once(groups_to_modify: list[str], expected_counts: dict[str, int]) -> None:
    """Each histidine used to add a second sidechain AND a second backbone group."""
    _, counts = io_functions.identify_used_residues("AHA", groups_to_modify)
    assert counts == expected_counts


def test_histidine_info_is_printed_once(capsys: pytest.CaptureFixture[str]) -> None:
    io_functions.identify_used_residues("HHAHH", ["HIP"])
    assert capsys.readouterr().out.count("Assuming all HIS residues") == 1


def test_more_than_one_histidine_group_fails_only_if_sequence_has_histidine() -> None:
    with pytest.raises(SSSException):
        io_functions.identify_used_residues("AHA", ["HIE", "HIP"])

    # no histidine in the sequence, so there's nothing ambiguous (but nothing to modify either)
    with pytest.raises(SSSException):
        io_functions.identify_used_residues("AAA", ["HIE", "HIP"])
    updated, _ = io_functions.identify_used_residues("AAA", ["ALA", "HIE", "HIP"])
    assert updated == ["ALA"]


def test_invalid_residues_fail_loudly() -> None:
    """Unsanitized input used to surface as a bare KeyError."""
    with pytest.raises(SSSException):
        io_functions.identify_used_residues("AXA", ["ALA"])
    with pytest.raises(SSSException):
        io_functions.identify_used_residues("aaa", ["ALA"])


@pytest.mark.parametrize("histidine_group", ["HIE", "HID", "HIP"])
def test_group_totals_add_up(histidine_group: str) -> None:
    """
    For any sequence: one backbone group per residue (PEP_PRO_BB for proline,
    PEP_BB otherwise) and one sidechain group per non-glycine residue.
    """
    rng = random.Random(RANDOM_SEED)
    for _ in range(NUMBER_OF_RANDOM_SEQUENCES):
        sequence = _random_sequence(rng)
        # every residue has one of the two backbone groups, so at least one group is always present
        _, counts = io_functions.identify_used_residues(sequence, ["PEP_BB", "PEP_PRO_BB", histidine_group])

        number_of_prolines = sequence.count("P")
        number_of_glycines = sequence.count("G")
        backbones = counts.get("PEP_BB", 0) + counts.get("PEP_PRO_BB", 0)
        sidechains = sum(count for group, count in counts.items() if group not in ["PEP_BB", "PEP_PRO_BB"])

        assert backbones == len(sequence)
        assert counts.get("PEP_PRO_BB", 0) == number_of_prolines
        assert sidechains == len(sequence) - number_of_glycines
        assert counts.get(histidine_group, 0) == sequence.count("H")


def test_W_solv_max_with_modified_histidine() -> None:
    """W_solv^max of 'AHA' when HIP is the histidine group, worked out by hand."""
    _, counts = io_functions.identify_used_residues("AHA", ["HIP"])

    def backbone_correction(group: str) -> float:
        return configs.SASA_MAX[group][1] / configs.SASA_MAX["GLY"][1]

    expected = (
        2 * (configs.FOS_baseline["ALA"] + configs.FOS_baseline["PEP_BB"] * backbone_correction("ALA"))
        + configs.FOS_baseline["HIP"]
        + configs.FOS_baseline["PEP_BB"] * backbone_correction("HIP")
    )
    W_solv_max = offset_calculator.get_offset_W_solv_max(counts, ["HIP"], 0)
    assert W_solv_max == pytest.approx(expected, rel=1e-12)


def test_phi_with_histidine_matches_sequence_without_double_counting() -> None:
    """
    phi from a histidine offset should equal the change in the one histidine's
    sidechain FOS divided by W_solv^max.
    """
    offset_kcal_per_mol = -1.0
    updated, counts = io_functions.identify_used_residues("GAHAG", ["HIE"])
    phi, wt_W_solv_max, altered_W_solv_max = fos_calcs.get_explicit_phi(counts, updated, offset_kcal_per_mol)

    assert altered_W_solv_max - wt_W_solv_max == pytest.approx(offset_kcal_per_mol, rel=1e-12)
    assert phi == pytest.approx(100 * offset_kcal_per_mol / wt_W_solv_max, rel=1e-12)


def test_parse_residue_string_histidine_options() -> None:
    assert io_functions.parse_residue_string("HIS") == ["HIE"]
    assert io_functions.parse_residue_string("HIP_ALA") == ["ALA", "HIP"]
    assert io_functions.parse_residue_string("his_hid") == ["HID", "HIE"]

    # 'all' uses HIE as the one histidine group
    all_groups = io_functions.parse_residue_string("all")
    assert "HIE" in all_groups
    assert "HID" not in all_groups
    assert "HIP" not in all_groups


def test_parse_residue_string_proline_pep() -> None:
    assert io_functions.parse_residue_string("ALA_PEP-BB", PRO_PEP=True) == ["ALA", "PEP_BB", "PEP_PRO_BB"]
    assert io_functions.parse_residue_string("ALA_PEP-BB", PRO_PEP=False) == ["ALA", "PEP_BB"]

    # --proline-pep only matters if the backbone is being changed
    assert io_functions.parse_residue_string("ALA", PRO_PEP=True) == ["ALA"]
