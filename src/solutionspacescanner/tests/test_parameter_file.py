"""
Tests for rewriting ABSINTH parameter files (rewire_parameter_lines() and
update_ABSINTH_parameter_file()) and for parsing MTFE files.
"""

import shutil
from pathlib import Path

import pytest

import solutionspacescanner
from solutionspacescanner import configs, io_functions
from solutionspacescanner.io_functions import FOS_MODE_MTFE, FOS_MODE_OFFSET, FOS_MODE_PERCENTAGE, FOS_MODE_VALUE
from solutionspacescanner.sssexception import SSSException

PARAMETER_FILE = solutionspacescanner.get_data("test_data/abs3.2_opls.prm")
MTFE_FILE_SCALAR_1 = solutionspacescanner.get_data("test_data/good_mtfe_scalar_1.mtfe")
MTFE_FILE_SCALAR_7 = solutionspacescanner.get_data("test_data/good_mtfe.mtfe")

# lines at the top of every file sss writes (plus one more in MTFE mode)
HEADER_LINES = 2


def _fos_lines(lines: list[str]) -> dict[str, str]:
    """Map solvation group -> the full FOS line for every FOS line in a parameter file."""
    fos_lines = {}
    for line in lines:
        fields = line.split("#")[0].split()
        if len(fields) == 3 and fields[0].lower() == "fos":
            fos_lines[fields[1].upper()] = line
    return fos_lines


def _fos_value(line: str) -> str:
    """The FOS value field of a FOS line, as written."""
    return line.split("#")[0].split()[2]


def _copy_parameter_file(directory: Path, drop_group: str | None = None, extra_lines: list[str] | None = None) -> Path:
    """Copy the test parameter file, optionally removing one group's FOS line or adding lines."""
    lines = io_functions.readfile(PARAMETER_FILE)
    if drop_group is not None:
        lines = [line for line in lines if _fos_lines([line]).keys() != {drop_group}]
    lines = lines + (extra_lines or [])

    copy = directory / "params.prm"
    copy.write_text("".join(lines))
    return copy


# ..........................................................................................
# rewire_parameter_lines
# ..........................................................................................


def test_offset_mode_only_changes_requested_groups() -> None:
    original = io_functions.readfile(PARAMETER_FILE)
    rewired = io_functions.rewire_parameter_lines(original, ["ALA", "PEP_BB"], FOS_MODE_OFFSET, 0.0, 1.0)

    assert len(rewired) == len(original)
    changed = [(before, after) for before, after in zip(original, rewired) if before != after]
    assert len(changed) == 2

    rewired_fos = _fos_lines(rewired)
    assert _fos_value(rewired_fos["ALA"]) == "2.90000"
    assert _fos_value(rewired_fos["PEP_BB"]) == "-9.10000"
    assert "UPDATED by sss" in rewired_fos["ALA"]


def test_value_mode_sets_absolute_value() -> None:
    original = io_functions.readfile(PARAMETER_FILE)
    rewired = io_functions.rewire_parameter_lines(original, ["TRP", "HIP"], FOS_MODE_VALUE, -3.25, 0.0)
    rewired_fos = _fos_lines(rewired)
    assert _fos_value(rewired_fos["TRP"]) == "-3.25000"
    assert _fos_value(rewired_fos["HIP"]) == "-3.25000"


def test_percentage_grid_offsets_are_written_exactly() -> None:
    """Values used to be written to 2 dp, losing half of each 0.005 kcal/mol percentage-mode step."""
    original = io_functions.readfile(PARAMETER_FILE)
    rewired = io_functions.rewire_parameter_lines(original, ["ALA", "VAL"], FOS_MODE_PERCENTAGE, 0.0, -0.035)
    rewired_fos = _fos_lines(rewired)
    assert _fos_value(rewired_fos["ALA"]) == "1.86500"
    assert _fos_value(rewired_fos["VAL"]) == "1.96500"


def test_small_mtfe_offsets_are_not_rounded_away() -> None:
    """With SCALAR 1 most of the offsets used to vanish entirely when rounded to 2 dp."""
    offsets = io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_1)
    original = io_functions.readfile(PARAMETER_FILE)
    groups = ["ALA", "GLU", "CYS"]
    rewired_fos = _fos_lines(io_functions.rewire_parameter_lines(original, groups, FOS_MODE_MTFE, 0.0, offsets))

    for group in groups:
        expected = configs.FOS_baseline[group] + offsets[group]
        assert float(_fos_value(rewired_fos[group])) == pytest.approx(expected, abs=1e-12)

    assert _fos_value(rewired_fos["ALA"]) == "1.89531"


def test_mtfe_mode_only_rewires_hie() -> None:
    """
    In MTFE mode the HIS offset is applied to HIE only, and HID/HIP keep their
    original values (an intentional choice, documented in parse_mtfe_file()).
    """
    offsets = io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_7)
    groups = io_functions.parse_residue_string("all")
    original = io_functions.readfile(PARAMETER_FILE)
    rewired_fos = _fos_lines(io_functions.rewire_parameter_lines(original, groups, FOS_MODE_MTFE, 0.0, offsets))
    original_fos = _fos_lines(original)

    assert rewired_fos["HIE"] != original_fos["HIE"]
    assert rewired_fos["HID"] == original_fos["HID"]
    assert rewired_fos["HIP"] == original_fos["HIP"]


def test_missing_group_is_an_error(tmp_path: Path) -> None:
    lines = io_functions.readfile(str(_copy_parameter_file(tmp_path, drop_group="ALA")))
    with pytest.raises(SSSException):
        io_functions.rewire_parameter_lines(lines, ["ALA", "CYS"], FOS_MODE_OFFSET, 0.0, 1.0)


def test_duplicate_group_is_an_error(tmp_path: Path) -> None:
    lines = io_functions.readfile(str(_copy_parameter_file(tmp_path, extra_lines=["fos  ALA 1.9\n"])))
    with pytest.raises(SSSException):
        io_functions.rewire_parameter_lines(lines, ["ALA"], FOS_MODE_OFFSET, 0.0, 1.0)


def test_unreadable_fos_value_is_an_error() -> None:
    """A FOS value that isn't a number fails loudly - unless it's about to be replaced outright."""
    lines = ["fos  ALA not_a_number\n"]
    with pytest.raises(SSSException):
        io_functions.rewire_parameter_lines(lines, ["ALA"], FOS_MODE_OFFSET, 0.0, 1.0)

    rewired = io_functions.rewire_parameter_lines(lines, ["ALA"], FOS_MODE_VALUE, 2.0, 0.0)
    assert _fos_value(rewired[0]) == "2.00000"


@pytest.mark.parametrize(
    "fos_mode, offset",
    [
        # not a mode
        (0, 1.0),
        (5, 1.0),
        # MTFE mode needs a dictionary of offsets
        (FOS_MODE_MTFE, 1.0),
        # offset and percentage modes need a single offset
        (FOS_MODE_OFFSET, {"ALA": 1.0}),
        (FOS_MODE_PERCENTAGE, {"ALA": 1.0}),
    ],
)
def test_invalid_mode_or_offset_is_an_error(fos_mode: int, offset: float | dict[str, float]) -> None:
    original = io_functions.readfile(PARAMETER_FILE)
    with pytest.raises(SSSException):
        io_functions.rewire_parameter_lines(original, ["ALA"], fos_mode, 0.0, offset)


# ..........................................................................................
# update_ABSINTH_parameter_file
# ..........................................................................................


def test_written_file_has_header_and_otherwise_matches_input(tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    io_functions.update_ABSINTH_parameter_file(PARAMETER_FILE, str(output), ["LEU"], FOS_MODE_OFFSET, 0.0, -0.5)

    written = output.read_text().splitlines(keepends=True)
    assert solutionspacescanner.__version__ in written[0]

    original = io_functions.readfile(PARAMETER_FILE)
    body = written[HEADER_LINES:]
    assert body == io_functions.rewire_parameter_lines(original, ["LEU"], FOS_MODE_OFFSET, 0.0, -0.5)


def test_failure_writes_nothing(tmp_path: Path) -> None:
    """A duplicate group used to leave a half-written output file behind."""
    parameter_file = _copy_parameter_file(tmp_path, extra_lines=["fos  ALA 1.9\n"])
    output = tmp_path / "out.prm"

    with pytest.raises(SSSException):
        io_functions.update_ABSINTH_parameter_file(
            str(parameter_file), str(output), ["ALA"], FOS_MODE_OFFSET, 0.0, 1.0
        )
    assert not output.exists()


def test_failure_never_touches_existing_files(tmp_path: Path) -> None:
    """
    Writing the output over the input, with a group missing from the file, used
    to DELETE the input file.
    """
    parameter_file = _copy_parameter_file(tmp_path, drop_group="ALA")
    original_bytes = parameter_file.read_bytes()

    with pytest.raises(SSSException):
        io_functions.update_ABSINTH_parameter_file(
            str(parameter_file), str(parameter_file), ["ALA"], FOS_MODE_OFFSET, 0.0, 1.0
        )
    assert parameter_file.read_bytes() == original_bytes


def test_output_can_overwrite_input(tmp_path: Path) -> None:
    parameter_file = tmp_path / "params.prm"
    shutil.copy(PARAMETER_FILE, parameter_file)

    io_functions.update_ABSINTH_parameter_file(
        str(parameter_file), str(parameter_file), ["ALA"], FOS_MODE_OFFSET, 0.0, 1.0
    )
    assert _fos_value(_fos_lines(io_functions.readfile(str(parameter_file)))["ALA"]) == "2.90000"


# ..........................................................................................
# parse_mtfe_file
# ..........................................................................................


def test_mtfe_offsets_are_scaled_and_converted_to_kcal() -> None:
    offsets_scalar_1 = io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_1)
    offsets_scalar_7 = io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_7)

    assert len(offsets_scalar_1) == 23
    for group, offset in offsets_scalar_1.items():
        assert offsets_scalar_7[group] == pytest.approx(7 * offset, abs=1e-12)

    # ALA is -4.69 cal/mol/residue in the file
    assert offsets_scalar_1["ALA"] == pytest.approx(-4.69 / configs.CAL_PER_KCAL, abs=1e-15)


def test_mtfe_malformed_line_is_reported(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """Lines that aren't a name-value pair used to be dropped without a word."""
    mtfe_file = tmp_path / "with_junk.mtfe"
    mtfe_file.write_text(Path(MTFE_FILE_SCALAR_1).read_text() + "\nTHIS LINE HAS FOUR FIELDS\n")

    offsets = io_functions.parse_mtfe_file(str(mtfe_file))
    assert offsets == io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_1)
    assert "Skipping line that is not a <name> <value> pair: THIS LINE HAS FOUR FIELDS" in capsys.readouterr().out


def test_mtfe_zero_values_count_as_defined() -> None:
    """A value of 0 must count as defined (CYS is 0 in the shipped files)."""
    offsets = io_functions.parse_mtfe_file(MTFE_FILE_SCALAR_1)
    assert offsets["CYS"] == 0.0
