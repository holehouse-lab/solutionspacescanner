"""
End-to-end tests for the sss command-line tool (cli.py).
"""

import os
import subprocess
import sys
from pathlib import Path

import pytest

import solutionspacescanner
from solutionspacescanner import cli, configs, io_functions

PARAMETER_FILE = solutionspacescanner.get_data("abs3.2_opls.prm")
MTFE_FILE = solutionspacescanner.get_data("1MUREA.mtfe")

# every residue plus the peptide backbone, as used in cli_tests.sh
ALL_RESIDUE_STRING = "ALA_CYS_ASP_GLU_PHE_HIS_ILE_LYS_LEU_MET_ASN_PRO_GLN_ARG_SER_THR_VAL_TRP_TYR_PEP-BB"
P53_FRAGMENT = "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP"
P53_FRAGMENT_PLUS_ALL = P53_FRAGMENT + "ACDEFGHIKLMNPQRSTVWY"

# the commands from cli_tests.sh (minus -f/-o, which every test adds)
CLI_TEST_SCENARIOS = [
    ["-r", ALL_RESIDUE_STRING, "--fos_offset", "1"],
    ["-r", ALL_RESIDUE_STRING, "--fos_offset", "-1"],
    ["-r", ALL_RESIDUE_STRING, "--fos_value", "100"],
    ["-r", ALL_RESIDUE_STRING, "--fos_value", "-100"],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "2", "--sequence", P53_FRAGMENT],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "-2", "--sequence", P53_FRAGMENT],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "-2", "--sequence", P53_FRAGMENT, "--proline-pep"],
    ["-r", ALL_RESIDUE_STRING, "--mtfe_file", MTFE_FILE],
    ["-r", ALL_RESIDUE_STRING, "--mtfe_file", MTFE_FILE, "--sequence", P53_FRAGMENT],
    ["-r", ALL_RESIDUE_STRING, "--mtfe_file", MTFE_FILE, "--sequence", P53_FRAGMENT, "--proline-pep"],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "2", "--sequence", P53_FRAGMENT_PLUS_ALL],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "-2", "--sequence", P53_FRAGMENT_PLUS_ALL],
    ["-r", ALL_RESIDUE_STRING, "--fos_percentage", "-2", "--sequence", P53_FRAGMENT_PLUS_ALL, "--proline-pep"],
    ["-r", ALL_RESIDUE_STRING, "--mtfe_file", MTFE_FILE, "--sequence", P53_FRAGMENT_PLUS_ALL],
    ["-r", ALL_RESIDUE_STRING, "--mtfe_file", MTFE_FILE, "--sequence", P53_FRAGMENT_PLUS_ALL, "--proline-pep"],
]


def _run_sss(arguments: list[str], output: Path) -> int:
    """Run sss on the shipped parameter file, writing to `output`, and return the exit status."""
    return cli.main(["-f", PARAMETER_FILE, "-o", str(output), *arguments])


def _fos_values(parameter_file: str | Path) -> dict[str, str]:
    """Map solvation group -> FOS value (as written) for every FOS line in a parameter file."""
    fos_values = {}
    for line in io_functions.readfile(str(parameter_file)):
        fields = line.split("#")[0].split()
        if len(fields) == 3 and fields[0].lower() == "fos":
            fos_values[fields[1].upper()] = fields[2]
    return fos_values


@pytest.mark.parametrize("arguments", CLI_TEST_SCENARIOS)
def test_cli_test_scenarios_run(arguments: list[str], tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(arguments, output) == cli.EXIT_SUCCESS
    assert output.exists()


def test_offset_mode(tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(["-r", "ALA_LEU", "--fos_offset", "1"], output) == cli.EXIT_SUCCESS

    original = _fos_values(PARAMETER_FILE)
    rewired = _fos_values(output)
    assert rewired["ALA"] == "2.90000"
    assert rewired["LEU"] == "3.30000"

    # nothing else changes
    for group in original:
        if group not in ["ALA", "LEU"]:
            assert rewired[group] == original[group]


def test_offset_mode_with_sequence_reports_phi(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """A -1 kcal/mol offset on the backbone of polyglycine changes W_solv^max by 1/10.1 = 9.901 %."""
    output = tmp_path / "out.prm"
    arguments = ["-r", "PEP-BB", "--fos_offset", "-1", "--sequence", "GGGGG"]
    assert _run_sss(arguments, output) == cli.EXIT_SUCCESS
    assert "Delta Phi: 9.901 %" in capsys.readouterr().out


def test_zero_offset_counts_as_a_mode(tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(["-r", "ALA", "--fos_offset", "0"], output) == cli.EXIT_SUCCESS
    assert _fos_values(output)["ALA"] == "1.90000"


def test_value_mode(tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(["-r", "TRP_TYR", "--fos_value", "-2.5"], output) == cli.EXIT_SUCCESS
    rewired = _fos_values(output)
    assert rewired["TRP"] == "-2.50000"
    assert rewired["TYR"] == "-2.50000"


def test_percentage_mode(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    """The offset found for this case by v0.1.4 is -2.595 kcal/mol."""
    output = tmp_path / "out.prm"
    arguments = ["-r", "ALA_LEU_PEP-BB", "--fos_percentage", "5", "--sequence", P53_FRAGMENT]
    assert _run_sss(arguments, output) == cli.EXIT_SUCCESS

    rewired = _fos_values(output)
    assert rewired["ALA"] == "%.5f" % (configs.FOS_baseline["ALA"] - 2.595)
    assert rewired["LEU"] == "%.5f" % (configs.FOS_baseline["LEU"] - 2.595)
    assert rewired["PEP_BB"] == "%.5f" % (configs.FOS_baseline["PEP_BB"] - 2.595)
    assert "Delta Phi: 5.000 %" in capsys.readouterr().out


def test_percentage_mode_only_rewires_groups_in_the_sequence(tmp_path: Path) -> None:
    """P53_FRAGMENT has no cysteine, so CYS is left alone even though it was asked for."""
    output = tmp_path / "out.prm"
    arguments = ["-r", "ALA_CYS", "--fos_percentage", "1", "--sequence", P53_FRAGMENT]
    assert _run_sss(arguments, output) == cli.EXIT_SUCCESS
    assert _fos_values(output)["CYS"] == _fos_values(PARAMETER_FILE)["CYS"]
    assert _fos_values(output)["ALA"] != _fos_values(PARAMETER_FILE)["ALA"]


def test_mtfe_mode(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(["-r", "ALA", "--mtfe_file", MTFE_FILE], output) == cli.EXIT_SUCCESS

    # -r is ignored in MTFE mode, so say so
    assert "-r is ignored" in capsys.readouterr().out

    offsets = io_functions.parse_mtfe_file(MTFE_FILE)
    original = _fos_values(PARAMETER_FILE)
    rewired = _fos_values(output)
    assert float(rewired["TRP"]) == pytest.approx(configs.FOS_baseline["TRP"] + offsets["TRP"], abs=1e-12)
    assert float(rewired["HIE"]) == pytest.approx(configs.FOS_baseline["HIE"] + offsets["HIE"], abs=1e-12)

    # MTFE mode only rewires HIE, not HID or HIP
    assert rewired["HID"] == original["HID"]
    assert rewired["HIP"] == original["HIP"]


def test_version(capsys: pytest.CaptureFixture[str]) -> None:
    assert cli.main(["--version"]) == cli.EXIT_SUCCESS
    assert solutionspacescanner.__version__ in capsys.readouterr().out


def test_default_output_filename(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    assert cli.main(["-f", PARAMETER_FILE, "-r", "ALA", "--fos_offset", "1"]) == cli.EXIT_SUCCESS
    assert (tmp_path / cli.DEFAULT_OUTPUT_FILENAME).exists()


@pytest.mark.parametrize(
    "arguments",
    [
        # no way to change the FOS values
        ["-r", "ALA"],
        # more than one way to change the FOS values
        ["-r", "ALA", "--fos_offset", "1", "--fos_value", "2"],
        ["-r", "ALA", "--fos_offset", "1", "--mtfe_file", MTFE_FILE],
        ["-r", "ALA", "--fos_percentage", "1", "--fos_value", "2", "--sequence", P53_FRAGMENT],
        # no residue string or MTFE file
        ["--fos_offset", "1"],
        # percentage mode needs a sequence
        ["-r", "ALA", "--fos_percentage", "1"],
        # bad residue string / sequence
        ["-r", "DOG_CAT", "--fos_offset", "1"],
        ["-r", "ALA", "--fos_offset", "1", "--sequence", "ALAXLA"],
        # none of the groups are in the sequence
        ["-r", "TRP", "--fos_percentage", "1", "--sequence", "AAAA"],
        # MTFE file that doesn't exist
        ["--mtfe_file", "this_file_does_not_exist.mtfe"],
    ],
)
def test_bad_input_fails_without_writing(arguments: list[str], tmp_path: Path) -> None:
    output = tmp_path / "out.prm"
    assert _run_sss(arguments, output) == cli.EXIT_FAILURE
    assert not output.exists()


def test_multiple_modes_error_names_the_flags(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    _run_sss(["-r", "ALA", "--fos_offset", "1", "--fos_value", "2"], tmp_path / "out.prm")
    assert "--fos_offset and --fos_value" in capsys.readouterr().out


def test_missing_parameter_file(tmp_path: Path) -> None:
    assert cli.main(["-r", "ALA", "--fos_offset", "1", "-o", str(tmp_path / "out.prm")]) == cli.EXIT_FAILURE
    missing = str(tmp_path / "missing.prm")
    assert cli.main(["-f", missing, "-r", "ALA", "--fos_offset", "1"]) == cli.EXIT_FAILURE


def test_non_numeric_values_are_rejected_by_argparse() -> None:
    with pytest.raises(SystemExit) as exit_info:
        cli.main(["-f", PARAMETER_FILE, "-r", "ALA", "--fos_offset", "one"])
    assert exit_info.value.code == 2


def test_failure_with_output_over_input_keeps_input(tmp_path: Path) -> None:
    """Writing over the input with a group missing from the file used to delete the input file."""
    parameter_file = tmp_path / "params.prm"
    lines = [line for line in io_functions.readfile(PARAMETER_FILE) if not line.startswith("fos              ALA ")]
    parameter_file.write_text("".join(lines))
    original_bytes = parameter_file.read_bytes()

    status = cli.main(["-f", str(parameter_file), "-o", str(parameter_file), "-r", "ALA", "--fos_offset", "1"])
    assert status == cli.EXIT_FAILURE
    assert parameter_file.read_bytes() == original_bytes


def test_module_runs_as_a_script(tmp_path: Path) -> None:
    """`python -m solutionspacescanner.cli` behaves like the installed `sss` command."""

    # make sure the subprocess imports the same copy of the package this test is using
    package_parent = str(Path(solutionspacescanner.__file__).parent.parent)
    environment = dict(os.environ)
    environment["PYTHONPATH"] = os.pathsep.join([package_parent, environment.get("PYTHONPATH", "")])

    output = tmp_path / "out.prm"
    arguments = ["-f", PARAMETER_FILE, "-o", str(output), "-r", "ALA", "--fos_offset", "1"]
    result = subprocess.run(
        [sys.executable, "-m", "solutionspacescanner.cli", *arguments],
        capture_output=True,
        text=True,
        env=environment,
        check=False,
    )
    assert result.returncode == cli.EXIT_SUCCESS, result.stdout + result.stderr
    assert _fos_values(output)["ALA"] == "2.90000"

    # and errors give a non-zero exit status rather than a traceback
    result = subprocess.run(
        [sys.executable, "-m", "solutionspacescanner.cli", "-f", PARAMETER_FILE, "-r", "ALA"],
        capture_output=True,
        text=True,
        env=environment,
        check=False,
    )
    assert result.returncode == cli.EXIT_FAILURE
    assert "Traceback" not in result.stdout + result.stderr
