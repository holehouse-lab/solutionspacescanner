"""
Tests for configs.py - the lookup tables everything else is built on - and for
the data files shipped with the package.
"""

import os

import pytest

import solutionspacescanner
from solutionspacescanner import configs, io_functions

# the ABSINTH parameter file that ships with the package (taken from CAMPARI)
SHIPPED_PARAMETER_FILE = solutionspacescanner.get_data("abs3.2_opls.prm")

# data files that must be present in an installed copy of the package
SHIPPED_DATA_FILES = [
    "abs3.2_opls.prm",
    "1MUREA.mtfe",
    "look_and_say.dat",
    "test_data/abs3.2_opls.prm",
    "test_data/good_mtfe.mtfe",
    "test_data/good_mtfe_scalar_1.mtfe",
    "test_data/bad_mtfe.mtfe",
    "test_data/1MUREA_HIE.mtfe",
]


def _read_fos_values(filename: str) -> dict[str, float]:
    """Return a dictionary of solvation group -> FOS value (kcal/mol) from a parameter file."""
    fos_values = {}
    for line in io_functions.readfile(filename):
        fields = line.split("#")[0].split()
        if len(fields) == 3 and fields[0].lower() == "fos":
            fos_values[fields[1].upper()] = float(fields[2])
    return fos_values


@pytest.mark.parametrize("relative_path", SHIPPED_DATA_FILES)
def test_data_files_are_shipped(relative_path: str) -> None:
    """Every data file sss relies on should exist (this caught missing package data in 0.1.0)."""
    assert os.path.isfile(solutionspacescanner.get_data(relative_path))


def test_get_valid_one_letter_residues() -> None:
    """Used to raise NameError because of a typo in the dictionary name."""
    one_letter = configs.get_valid_one_letter_residues()

    # 19 sidechain-bearing residues - glycine has no sidechain solvation group
    assert one_letter == sorted(set(configs.AAs) - {"G"})


def test_valid_solvation_groups() -> None:
    """Every solvation group sss knows about should have a baseline FOS value."""
    for solvation_group in configs.get_valid_solgroups():
        assert solvation_group in configs.FOS_baseline


def test_valid_three_letter_residues_include_backbones_and_histidines() -> None:
    """The residue string accepts HIS/HIE/HID/HIP and the two backbone groups."""
    three_letter = configs.get_valid_three_letter_residues()
    for residue in ["HIS", "HIE", "HID", "HIP", "PEP-BB", "PEP-PRO-BB"]:
        assert residue in three_letter

    # glycine has no sidechain group - the backbone has to be changed with PEP-BB instead
    assert "GLY" not in three_letter


def test_one_letter_mapping_covers_every_amino_acid_except_glycine() -> None:
    """identify_used_residues() relies on every non-glycine residue mapping to a solvation group."""
    assert set(configs.ONELETTER_TO_SOLVATION_GROUP) == set(configs.AAs) - {"G"}


def test_every_sidechain_group_has_sasa() -> None:
    """get_offset_W_solv_max() looks up the backbone SASA of every sidechain group."""
    sidechain_groups = set(configs.FOS_baseline) - {"PEP_BB", "PEP_PRO_BB"}
    for solvation_group in sidechain_groups:
        assert solvation_group in configs.SASA_MAX
        assert len(configs.SASA_MAX[solvation_group]) == 2
        assert configs.SASA_MAX[solvation_group][1] > 0

    # glycine is the reference for the backbone correction factor
    assert configs.SASA_MAX["GLY"][1] > 0


def test_baseline_fos_values_match_shipped_parameter_file() -> None:
    """
    configs.FOS_baseline is hardcoded, so make sure it agrees with the ABSINTH
    parameter file it was taken from - phi is calculated from FOS_baseline while
    the parameter file is what actually gets rewired.
    """
    parameter_file_fos = _read_fos_values(SHIPPED_PARAMETER_FILE)
    for solvation_group, baseline_kcal_per_mol in configs.FOS_baseline.items():
        assert parameter_file_fos[solvation_group] == pytest.approx(baseline_kcal_per_mol, abs=1e-12)


def test_output_precision_keeps_percentage_grid_and_mtfe_offsets() -> None:
    """The written precision must be fine enough for the 0.005 kcal/mol percentage-mode grid."""
    smallest_written_step = 10.0 ** (-configs.FOS_DECIMAL_PLACES)
    assert smallest_written_step <= configs.W_SOLV_MAX_OFFSET_RESOLUTION / 10
