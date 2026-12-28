"""
cli.py

The ``sss`` command-line tool, which rewires the reference free energies of
solvation (FOS) in an ABSINTH parameter file.

sss can change the FOS of one or more solvation groups in one of four ways
(only one can be used at a time):

1. ``--fos_offset``: add a fixed offset (kcal/mol) to each group.
2. ``--fos_value``: set each group to an absolute value (kcal/mol).
3. ``--fos_percentage``: add the offset that changes W_solv^max of a given
   sequence by a given percentage (phi). Needs ``--sequence``.
4. ``--mtfe_file``: add a per-group offset defined in an MTFE file.

This module is installed as the ``sss`` entry point (see pyproject.toml) and
can also be run as ``python -m solutionspacescanner.cli``.
"""

import argparse
import sys
from collections.abc import Sequence
from typing import NamedTuple

from . import fos_calcs, io_functions
from .io_functions import FOS_MODE_MTFE, FOS_MODE_OFFSET, FOS_MODE_PERCENTAGE, FOS_MODE_VALUE
from .solutionspacescanner import __version__, release_date
from .sssexception import SSSException

# name of the rewired parameter file if -o isn't passed
DEFAULT_OUTPUT_FILENAME = "new_params.prm"

# process exit statuses returned by main()
EXIT_SUCCESS = 0
EXIT_FAILURE = 1


class FOSChange(NamedTuple):
    """
    Everything ``io_functions.update_ABSINTH_parameter_file()`` needs to know
    about how the FOS values should change.

    Attributes
    ----------
    mode : int
        One of the FOS_MODE_* constants in ``io_functions``.

    groups : list of str
        Solvation groups to update in the parameter file.

    value : float
        Absolute FOS value (kcal/mol), used in value mode only.

    offset : float or dict of str to float
        FOS offset (kcal/mol): a single value in offset and percentage modes,
        or a dictionary of group to offset in MTFE mode.

    """

    mode: int
    groups: list[str]
    value: float
    offset: float | dict[str, float]


def build_parser() -> argparse.ArgumentParser:
    """
    Build the argument parser for ``sss``.

    Returns
    -------
    argparse.ArgumentParser
        Parser for the sss command-line arguments.

    """
    parser = argparse.ArgumentParser(
        prog="sss",
        description="Rewire the reference free energies of solvation (FOS) in an ABSINTH parameter file.",
    )

    parser.add_argument("-f", help="Input parameter file (requires an ABSINTH parameter file)")
    parser.add_argument("-r", help="Residue string (format ALA_CYS_ASP_GLU etc.)")
    parser.add_argument(
        "--fos_offset", type=float, help="Offset free energy of solvation (kcal/mol) being applied to each residue"
    )
    parser.add_argument(
        "--fos_value",
        type=float,
        help="Absolute value of the free energy of solvation (kcal/mol) being applied to each residue",
    )
    parser.add_argument(
        "--fos_percentage",
        type=float,
        help="A percentage as defined as phi (between -100 and +100) value. If set MUST also provide a sequence",
    )
    parser.add_argument("--sequence", help="Protein sequence used to calculate phi")
    parser.add_argument("-o", help="Output filename (default: %s)" % DEFAULT_OUTPUT_FILENAME)
    parser.add_argument(
        "--proline-pep",
        help="If included, proline backbone is altered like the peptide backbone (default off)",
        action="store_true",
    )
    parser.add_argument(
        "--mtfe_file", help="MTFE file that contains a mapping of residue to MTFE and a scaling factor"
    )
    parser.add_argument("--version", help="Print the current version string", action="store_true")

    return parser


def _print_banner() -> None:
    """
    Print the sss banner with the version and release date.
    """
    print("------------------------------------------------")
    print("  SolutionSpaceScanner (sss) version [%s] (%s)              " % (__version__, release_date))
    print("------------------------------------------------")


def _check_single_mode(args: argparse.Namespace) -> None:
    """
    Make sure exactly one way of changing the FOS values was requested.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments.

    Raises
    ------
    SSSException
        If none, or more than one, of --mtfe_file, --fos_offset, --fos_value
        and --fos_percentage were passed.

    """

    # note `is not None` rather than truthiness so that e.g. --fos_offset 0 counts
    requested_modes = [
        flag
        for flag, value in [
            ("--mtfe_file", args.mtfe_file),
            ("--fos_offset", args.fos_offset),
            ("--fos_value", args.fos_value),
            ("--fos_percentage", args.fos_percentage),
        ]
        if value is not None
    ]

    if len(requested_modes) == 0:
        io_functions.error_exit(
            "Please pass either a FOS (free energy of solvation) offset (--fos_offset), a FOS value "
            "(--fos_value), a FOS percentage (--fos_percentage) or an MTFE file (--mtfe_file)"
        )

    if len(requested_modes) > 1:
        io_functions.error_exit(
            "Can only apply changes one mode at a time, but got %s - please use only one"
            % (" and ".join(requested_modes))
        )


def _mtfe_mode(args: argparse.Namespace, seq: str | None) -> FOSChange:
    """
    Set up MTFE file mode, where every group gets its own offset from the file.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments.

    seq : str or None
        Sanitized sequence. If given, the resulting phi is printed.

    Returns
    -------
    FOSChange
        How the parameter file should be changed.

    """

    if args.proline_pep:
        print("WARNING: --proline-pep flag has no impact when MTFE file is used...")

    if args.r:
        print("WARNING: -r is ignored when an MTFE file is used - the MTFE file defines the offset for every group")

    # returns a dictionary where keys are solvation groups and values are
    # offsets to be applied to those groups
    FOS_offset = io_functions.parse_mtfe_file(args.mtfe_file)

    # makes sure we update ALL residues (note this includes HIE but not HID or HIP)
    SGs_to_modify = io_functions.parse_residue_string("all")

    # IF the sequence was provided and we know the per-residue change we can calculate
    # Phi for this sequence
    if seq is not None:
        fos_calcs.bonus_phi(SGs_to_modify, seq, FOS_offset)

    print(
        "Using MTFE file mode. Each residue will have an offset applied that is defined in the file [%s]"
        % (args.mtfe_file)
    )

    return FOSChange(FOS_MODE_MTFE, SGs_to_modify, 0.0, FOS_offset)


def _offset_mode(args: argparse.Namespace, SGs_to_modify: list[str], seq: str | None) -> FOSChange:
    """
    Set up offset mode, where a fixed offset is added to each group in the
    residue string.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments.

    SGs_to_modify : list of str
        Solvation groups parsed from the residue string.

    seq : str or None
        Sanitized sequence. If given, the resulting phi is printed.

    Returns
    -------
    FOSChange
        How the parameter file should be changed.

    """
    FOS_offset = float(args.fos_offset)

    # IF the sequence was provided
    if seq is not None:
        fos_calcs.bonus_phi(SGs_to_modify, seq, FOS_offset)

    print("Using FOS offset mode. Each residue will have an offset of %5.5f applied" % (FOS_offset))

    return FOSChange(FOS_MODE_OFFSET, SGs_to_modify, 0.0, FOS_offset)


def _value_mode(args: argparse.Namespace, SGs_to_modify: list[str]) -> FOSChange:
    """
    Set up value mode, where each group in the residue string is set to the
    same absolute FOS value (in kcal/mol).

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments.

    SGs_to_modify : list of str
        Solvation groups parsed from the residue string.

    Returns
    -------
    FOSChange
        How the parameter file should be changed.

    """
    FOS_value = float(args.fos_value)

    print("Using FOS value mode. Each residue will be set to a value of %5.5f " % (FOS_value))

    return FOSChange(FOS_MODE_VALUE, SGs_to_modify, FOS_value, 0.0)


def _percentage_mode(args: argparse.Namespace, SGs_to_modify: list[str], seq: str | None) -> FOSChange:
    """
    Set up percentage mode, where we find the fixed offset that changes
    W_solv^max of the sequence by the requested percentage (phi).

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments.

    SGs_to_modify : list of str
        Solvation groups parsed from the residue string.

    seq : str or None
        Sanitized sequence. Must be given in this mode.

    Returns
    -------
    FOSChange
        How the parameter file should be changed. Only groups that are
        actually present in the sequence are updated.

    Raises
    ------
    SSSException
        If no sequence was given.

    """

    # MUST have provided a sequence
    if seq is None:
        io_functions.error_exit("Must provide a valid amino acid sequence when using --fos_percentage")

    # figure out which of the residues that have been requested are actually relevant and count the ABSOLUTE number
    # of EVERY solvation group in the protein
    # After this  -> SG_count_dictionary is a dictionary that gives the number of EVERY solvation group present
    #             -> updated_SGs_to_modify is the subset of SGs that (a) we wanted to modify and (b) are present
    #                within the SG_count_dictionary
    (updated_SGs_to_modify, SG_count_dictionary) = io_functions.identify_used_residues(seq, SGs_to_modify)

    # compute the fixed offset that means the requested phi value is true
    FOS_offset = fos_calcs.compute_value_from_percentage(
        float(args.fos_percentage), SG_count_dictionary, updated_SGs_to_modify
    )

    # print the result of this change for completeness
    fos_calcs.bonus_phi(updated_SGs_to_modify, seq, FOS_offset)

    print("Using FOS percentage value. Each residue will have an offset of %5.5f." % (FOS_offset))

    return FOSChange(FOS_MODE_PERCENTAGE, updated_SGs_to_modify, 0.0, FOS_offset)


def run_sss(args: argparse.Namespace) -> int:
    """
    Run sss on already-parsed command-line arguments: work out how the FOS
    values should change and write the new parameter file.

    Parameters
    ----------
    args : argparse.Namespace
        Parsed command-line arguments (see ``build_parser()``).

    Returns
    -------
    int
        Process exit status (0 on success, 1 if required input is missing).

    Raises
    ------
    SSSException
        If any of the input is invalid (raised via ``io_functions.error_exit()``).

    """

    # parse input file (ABSINTH parameter file)
    if not args.f:
        print("Please pass an input ABSINTH parameter file ( -f <FILENAME> )")
        return EXIT_FAILURE

    # read the ABSINTH parameter file in - note no sanity checking is done when reading this file in...
    # this is just to check we can read the file OK before doing anything else
    try:
        io_functions.readfile(args.f)
    except OSError as error:
        io_functions.error_exit("Could not read the input parameter file [%s] (%s)" % (args.f, error))

    # if we didn't pass a residue string OR an MTFE file this is a problem - display
    # an error and QUIT
    if not args.r and args.mtfe_file is None:
        print("Please pass an input residue string (-r ALA_CYS_ASP_GLU etc.)")
        print("Each residue with three letter code separated by an underscore")
        return EXIT_FAILURE

    _check_single_mode(args)

    # note - ALL sanity checking done inside parse_residue_string and will error
    # and exit automatically if things go awry. MTFE mode doesn't use the residue string
    SGs_to_modify: list[str] = []
    if args.mtfe_file is None:
        SGs_to_modify = io_functions.parse_residue_string(args.r, args.proline_pep)

    seq = None
    if args.sequence:
        seq = io_functions.sanitize_sequence(args.sequence)

    ## sss lets you re-set the free-energy of solvation for one or more groups in four possible ways.
    ## These are offset_mode, value_mode, percentage_mode, input file mode
    if args.mtfe_file is not None:
        change = _mtfe_mode(args, seq)
    elif args.fos_offset is not None:
        change = _offset_mode(args, SGs_to_modify, seq)
    elif args.fos_value is not None:
        change = _value_mode(args, SGs_to_modify)
    else:
        change = _percentage_mode(args, SGs_to_modify, seq)

    # if we passed an outputfile set this, else use a default value for the output 'rewired' parameter file
    outname = args.o if args.o else DEFAULT_OUTPUT_FILENAME

    # write out a new ABSINTH parameter file
    io_functions.update_ABSINTH_parameter_file(
        args.f, outname, change.groups, change.mode, change.value, change.offset
    )

    return EXIT_SUCCESS


def main(argv: Sequence[str] | None = None) -> int:
    """
    Entry point for the ``sss`` command-line tool.

    Parameters
    ----------
    argv : sequence of str, optional
        Command-line arguments (without the program name). Defaults to
        ``sys.argv[1:]``.

    Returns
    -------
    int
        Process exit status: 0 on success and 1 on failure. Invalid
        arguments (e.g. a non-numeric --fos_offset) make argparse exit with
        status 2.

    """
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.version:
        print("Version: %s (%s)" % (__version__, release_date))
        return EXIT_SUCCESS

    _print_banner()

    try:
        return run_sss(args)

    # error_exit() has already printed the details of what went wrong, so finish with
    # a clean message and exit status rather than a traceback
    except SSSException as error:
        print(str(error).strip())
        return EXIT_FAILURE

    # e.g. an MTFE file that doesn't exist
    except OSError as error:
        print("\nERROR:  %s" % (error))
        return EXIT_FAILURE


if __name__ == "__main__":
    sys.exit(main())
