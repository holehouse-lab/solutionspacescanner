"""
io_functions

Code that deals with parsing/reading/reporting input and output


"""
from time import gmtime, strftime
from typing import NoReturn

from . import configs
from .sssexception import SSSException
from . import solutionspacescanner

# the three histidine solvation groups ABSINTH knows about (neutral with the proton on
# NE2 or ND1, and doubly protonated/charged). HIS itself is NOT a solvation group.
HISTIDINE_SGS = ['HIE', 'HID', 'HIP']

# FOS_MODE values used by update_ABSINTH_parameter_file()
FOS_MODE_OFFSET = 1      # --fos_offset
FOS_MODE_VALUE = 2       # --fos_value
FOS_MODE_PERCENTAGE = 3  # --fos_percentage
FOS_MODE_MTFE = 4        # --mtfe_file


## ******************************************************************
##
##
def readfile(filename: str) -> list[str]:
    """
    Function that takes a filestring as input and converts it into a list of lines,
    returning the list. Nothing fancy.

    Parameters
    ----------
    filename : str
        Path to the file to read.

    Returns
    -------
    list of str
        The lines of the file, each with its trailing newline.

    """
    with open(filename) as fh:
        content = fh.readlines()
    return content



## ******************************************************************
##
##
def error_exit(msg: str) -> NoReturn:
    """
    Function that takes an error message, prints it in a nicely formatted way
    and then triggers an exit with a custom exception.

    Parameters
    ----------
    msg : str
        The error message to print.

    Raises
    ------
    SSSException
        Always.

    """
    print("")
    print("###############################################################")
    print("\nERROR:  %s"  % str((msg)))
    print("")
    print("###############################################################")
    raise(SSSException('\n\nExiting gracefully. See error message above...'))



## ******************************************************************
##
##
def sanitize_sequence(s: str) -> str:
    """
    Function that parses protein string (one-letter amino acid sequence) and verifies each residue
    can be correctly dealt with.

    Parameters
    ----------
    s : str
        Amino acid sequence using one-letter codes. Case doesn't matter.

    Returns
    -------
    str
        The same sequence in upper case.

    Raises
    ------
    SSSException
        If the sequence contains anything other than the 20 standard amino
        acids (as defined in ``configs.AAs``).

    """

    seq = s.upper()
    for a in seq:
        if a not in configs.AAs:
            error_exit('---- Found invalid amino acid (%s)'%(a))
    return seq



## ******************************************************************
##
##
def parse_residue_string(rstring: str, PRO_PEP: bool = False) -> list[str]:
    """
    Function that takes an input residue string (``ALA_CYS_ASP_...``) and converts it into a list of valid
    solvation groups (SGs).

    Notable functionality:

    * GLY is ignored (for the peptide backbone to be changed the input value PEP-BB must be provided).

    * HIS is converted to HIE, which is how CAMPARI represents neutral histidine. HIE, HID and HIP
      can also be passed explicitly to target one specific histidine SG. Note that if a sequence is
      used to calculate phi, only ONE of HIS/HIE/HID/HIP can be passed (see
      ``identify_used_residues()``).

    * Only valid amino acid codes are processed - non-valid ones are ignored with a warning. Valid
      codes are the keys of ``configs.THREELETTER_TO_SOLAVTION_GROUP``.

    * The special string ``'all'`` returns every SG, with histidine represented by HIE only (HID and
      HIP are left out). ``PRO_PEP`` is ignored in this case and PEP_PRO_BB is always included. This
      is what's used in MTFE file mode.

    Parameters
    ----------
    rstring : str
        The rstring is a string that separates three-letter coded amino acids by an underscore, and is
        the raw input string provided to the sss tool (-r flag), e.g. ``'ALA_LEU_PEP-BB'``. Case
        doesn't matter, except for the special value ``'all'``.

    PRO_PEP : bool
        Flag that if True means we treat PEP_PRO_BB like PEP_BB, i.e. if PEP_BB is being changed then
        so is PEP_PRO_BB. Default is False.

    Returns
    -------
    list of str
        Sorted, non-redundant list of valid SGs that we are going to try and change. The groups that
        are actually changed will be a subset of these: those that are also present in the
        parameter file (and in the sequence, if one is used to calculate phi).

    Raises
    ------
    SSSException
        If none of the residues in the string are valid.

    """

    # firstly we extract the valid set of solvation groups and the valid set of three-letter
    # residues from .configs. Note these are both non-redundant ordered lists
    valid_SGs              = configs.get_valid_solgroups()
    valid_3letter_residues = configs.get_valid_three_letter_residues()

    # if 'all' passed we're using ALL solvation groups. Note the remove lines
    # here mean that the valid_SGs contain only HIE as the one histidine group
    if rstring == 'all':
        print("Using residue grouping: 'all'\n")
        valid_SGs.remove('HIP')
        valid_SGs.remove('HID')
        return valid_SGs

    # split the residue string up using '_'
    split_string = rstring.strip().upper().split("_")

    # define the list of SGs we will return
    return_SGs = []

    # for each residue name as extracted from the XXX_XXX_XXX string...
    for r in split_string:

        # if glycine is passed warn we can't use glycine and continue
        if r == 'GLY':
            print("[WARNING]: GLYCINE cannot be changed without changing ALL the backbone. To avoid unintented consequences, please use PEP-BB instead of GLY. This residue is being ignored")
            continue

        # if residue is not in the valid set of three-letter residue identifiers
        elif r not in valid_3letter_residues:
            print("[WARNING]: Residue [%s] is not recognized as a valid residue" %(r))
            continue

        # HIS is not a solvation group, so map it to HIE (note campari doesn't use HIS, so
        # neutral histidine is generally represented as HIE)
        elif r == 'HIS':
            print("[INFO]:    Defaulting HIS->HIE")
            return_SGs.append('HIE')
            continue

        # else lookup in the conversion table
        else:
            return_SGs.append(configs.THREELETTER_TO_SOLAVTION_GROUP[r])

    # check we found at least one residue...
    if len(return_SGs) == 0:
        error_exit("No viable residues were provided to change [%s] ..."%(rstring))

    # if this flag was true, and IF we had added the peptide backbone then ALSO add the
    # proline backbone
    if PRO_PEP:
        if 'PEP_BB' in return_SGs:
            return_SGs.append('PEP_PRO_BB')

    # finally remove any duplicates and sort for consistent behaviour
    return_SGs = sorted(set(return_SGs))

    return return_SGs



## ******************************************************************
##
##
def _add_to_count(SG_count_dictionary: dict[str, int], SG: str) -> None:
    """
    Increment the count for a solvation group, adding it if it isn't there yet.

    Parameters
    ----------
    SG_count_dictionary : dict of str to int
        Dictionary of solvation group to count. Modified in place.

    SG : str
        Solvation group to increment.

    """
    if SG not in SG_count_dictionary:
        SG_count_dictionary[SG] = 0
    SG_count_dictionary[SG] = SG_count_dictionary[SG] + 1



## ******************************************************************
##
##
def identify_used_residues(sequence: str, SGs_to_modify: list[str]) -> tuple[list[str], dict[str, int]]:
    """
    Takes in an amino acid sequence and a set of groups to modify and

    (1) updates the set of groups to ensure ONLY groups that are present in
        the sequence are considered and

    (2) calculates a dictionary mapping each solvation group (SG) to the number
        of times it appears in the sequence.

    This code is ONLY run when a sequence is passed, i.e. when computing a phi value.
    ``SGs_to_modify`` is a list of solvation groups as built from the residue
    string (i.e. ``-r ALA_CYS_HIS...``) by ``parse_residue_string()``.

    How residues are counted:

    * Every residue except proline contributes one PEP_BB group. Proline contributes
      a PEP_PRO_BB group instead.

    * Every residue except glycine contributes one sidechain group (PRO for proline).

    * Histidine contributes HIE, UNLESS exactly one of HIE/HID/HIP is being modified,
      in which case we assume EVERY histidine in the sequence is that type. Asking to
      modify more than one histidine SG for a sequence that contains histidine is an
      error, because we've no way to tell which histidines are which.

    Parameters
    ----------
    sequence : str
        Amino acid sequence (upper case one-letter codes, as returned by
        ``sanitize_sequence()``).

    SGs_to_modify : list of str
        This is a list of official solvation groups (SGs) that sss has been
        passed via the -r flag to modify (parsed from 3-letter codes into
        bona fide solvation groups already).

    Returns
    -------
    tuple : (updated_SGs_to_modify, SG_count_dictionary)

        updated_SGs_to_modify - this is the subset of the input list
        SGs_to_modify that are actually present in the sequence (any SGs that
        are not present are removed, with a warning).

        SG_count_dictionary - this is a dictionary of ALL solvation groups in the protein,
        essentially containing all the sequence information decomposed into a more convenient
        format for further work.

    Raises
    ------
    SSSException
        If the sequence contains invalid residues, if more than one histidine SG
        is being modified for a sequence that contains histidine, or if none of the
        SGs to modify are present in the sequence.

    """

    # this function assumes the sequence has already been through sanitize_sequence(), but the
    # check is cheap and a bad residue would otherwise surface as a confusing KeyError
    for position in sequence:
        if position not in configs.AAs:
            error_exit('Found invalid amino acid (%s) in sequence passed to identify_used_residues()' % (position))

    # work out which (if any) of the histidine solvation groups we've been asked to modify. Note
    # that HIS->HIE in parse_residue_string() so the ONLY possible histidine codes here are
    # HIE, HID, or HIP
    histidine_SGs_to_modify = [d for d in HISTIDINE_SGS if d in SGs_to_modify]

    if 'H' in sequence:

        # if multiple types of histidine were passed to modify then this should fail
        if len(histidine_SGs_to_modify) > 1:
            error_exit('Currently there is no way to distinguish between different histidine residues, please only try and modify one of HIS/HIE/HID/HIP')

        # if exactly one type of histidine was passed we're going to assume ALL histidines in the
        # sequence are of this type and modify all
        if len(histidine_SGs_to_modify) == 1:
            print('INFO: Assuming all HIS residues in the sequence are of the solvation group: %s' % (histidine_SGs_to_modify[0]))

    ##
    ## STAGE 1: Count ALL solvation groups within the polypeptide
    ##
    SG_count_dictionary: dict[str, int] = {}
    for position in sequence:

        # if gly increment backbone and continue
        if position == 'G':
            _add_to_count(SG_count_dictionary, 'PEP_BB')
            continue

        # if proline increment proline backbone and proline sidechain - note this means we
        # do NOT increment the PEP_BB when we get a proline
        elif position == 'P':
            _add_to_count(SG_count_dictionary, 'PRO')
            _add_to_count(SG_count_dictionary, 'PEP_PRO_BB')
            continue

        # if exactly one histidine SG is being modified every histidine is counted as that SG. Note
        # the continue - without it this residue would ALSO be counted as HIE below
        elif position == 'H' and len(histidine_SGs_to_modify) == 1:
            _add_to_count(SG_count_dictionary, histidine_SGs_to_modify[0])
            _add_to_count(SG_count_dictionary, 'PEP_BB')
            continue

        # convert amino acid residue into a pair of solvation groups
        # (BB and sidechain) and add these. Note a histidine we're not modifying ends up
        # here, and is counted using the ONELETTER_TO_SOLVATION_GROUP mapping (i.e. as HIE)
        sg = configs.ONELETTER_TO_SOLVATION_GROUP[position]
        _add_to_count(SG_count_dictionary, sg)
        _add_to_count(SG_count_dictionary, 'PEP_BB')

    ##
    ## STAGE 2: Cross-reference
    ##
    updated_SGs_to_modify = []
    firstime = True # this is actually for nice warning formatting...
    for sg in SGs_to_modify:
        if sg in SG_count_dictionary:
            updated_SGs_to_modify.append(sg)
        else:
            if firstime:
                print('\n')
                firstime=False
            print('***** [WARNING]: Solvation group %s was not found in sequence - removing this group from the set of residues to alter for the purposes of calculating Phi'%(sg))

    # if firsttime is false means one or more values were written, so add a trailing newline
    if firstime is False:
        print('\n')

    # IF none of the modified residues are left, throw and error!
    if len(updated_SGs_to_modify) == 0:
        error_exit("Using FOS percentage mode but none of the passed residues are found in the sequence")

    return (updated_SGs_to_modify, SG_count_dictionary)



## ******************************************************************
##
##
def _discard_comment(line):
    """
    Function that discards anything after the first comment symbol, which
    for ABSINTH parameter files is a '#'.

    For example, line

    "fos ALA -10 # this is a comment"

    would return

    "fos ALA -10"


    Parameters
    ..........

    line : string
        Input line from an ABSINTH parameter file

    Returns
    .......

    Same string with comments removed.

    """
    return line.strip().split('#')[0]



## ******************************************************************
##
##
def get_original_fos_values(filename):
    # for now this is hardcoded!!
    return configs.FOS_baseline



## ******************************************************************
##
##
def parse_mtfe_file(mtfe_file: str) -> dict[str, float]:
    """
    Function that takes in an MTFE file and returns a dictionary that maps solvation groups to
    the FOS offset (kcal/mol) to apply to them.

    Each offset is the MTFE value from the file (in cal/mol/residue) multiplied by the file's
    SCALAR and converted to kcal/mol.

    Some implementation details:

    * Duplicate names in the input file trigger an exception and exit.

    * Name-value pairs where the name isn't one of the expected names are skipped (with a message).

    * Lines that aren't a name-value pair (once comments are removed) are skipped with a warning.

    * If a value can't be cast to a float this triggers an exception and exit.

    * If any expected name is missing the function exits with an error.

    * The file defines HIS, and that one offset is returned for each of HIE, HID and HIP. Note
      that in MTFE mode, sss only writes the HIE value into the parameter file.

    Parameters
    ----------
    mtfe_file : str
        String that defines the location of an MTFE file, a text file with the following format::

            # comments start with a '#' symbol
            <name>  <value>

        Where name-value pairs reflect amino acid name and a signed value (cal/mol/residue)
        applied to those residues. The nineteen residues excluding GLY must be defined (using
        HIS for histidine), as must be PEP_BB, PEP_PRO_BB and SCALAR as three additional names.

    Returns
    -------
    dict of str to float

        Returns a dictionary of solvation group to offset (kcal/mol) that is guaranteed to be
        23 elements in length (the 21 groups in the file other than SCALAR, with HIS replaced
        by HIE, HID and HIP).

    Raises
    ------
    SSSException
        If a name is duplicated or missing, or a value can't be read as a number.

    """

    # EVERY one of these must be explicitly defined
    required_names = ['SCALAR',  'ALA',  'CYS',  'ASP',  'GLU',  'PHE',  'HIS',   'ILE',  'LYS',  'LEU',   'MET',   'ASN',   'PRO',   'GLN',   'ARG',   'SER',   'THR',   'VAL',   'TRP',   'TYR',   'PEP_BB',  'PEP_PRO_BB']

    # values start as None so we can tell 'not yet defined' apart from a value of 0
    MTFE_RETURN: dict[str, float | None] = {}
    for i in required_names:
        MTFE_RETURN[i] = None

    content = readfile(mtfe_file)


    print('-------------------------------------------------------')
    print('Parsing MTFE input file [%s]'%(mtfe_file))
    for line in content:

        # if a fully comment line, skip
        if len(line.strip()) < 1:
            continue

        if line.strip()[0] == '#':
            continue

        c = _discard_comment(line)

        c_split = c.split()

        # anything that isn't a name-value pair can't be used, so say so rather than dropping
        # it without a word
        if len(c_split) != 2:
            print('[WARNING]: Skipping line that is not a <name> <value> pair: %s' % (line.strip()))
            continue

        if c_split[0] not in required_names:
            print('%s not in expected inputs... skipping'%(c_split[0]))
            continue

        if MTFE_RETURN[c_split[0]] is not None:
            error_exit('Found duplicate of %s in MTFE input file. Exiting to be safe...'%(c_split[0]))

        try:
            MTFE_RETURN[c_split[0]] = float(c_split[1])
        except ValueError:
            error_exit('Unable to convert value to float on line %s'%(line))

    # check everything was defined, and build a dictionary that only holds numbers
    defined_values: dict[str, float] = {}
    for i in MTFE_RETURN:
        value = MTFE_RETURN[i]
        if value is None:
            error_exit('Input MTFE file did not define %s'%(i))
        defined_values[i] = value

    S = defined_values['SCALAR']
    final_mtfe_values = {}

    for i in defined_values:
        if i == 'SCALAR':
            print('SCALAR factor set to %3.3f' % (defined_values[i]))
            continue
        else:
            # convert cal/mol/res to kcal/mol/res
            final_mtfe_values[i] = (defined_values[i]*S)/configs.CAL_PER_KCAL
            print('Offset %s %.*f' % (i, configs.FOS_DECIMAL_PLACES, final_mtfe_values[i]))

    # FINALLY we add in additional offsets for derived residues
    for histidine_SG in HISTIDINE_SGS:
        final_mtfe_values[histidine_SG] = final_mtfe_values['HIS']

    # remove HIS (not used in parameter file)
    final_mtfe_values.pop('HIS')

    return final_mtfe_values



## ******************************************************************
##
##
def _new_fos_value(groupname: str,
                   original_value: str,
                   FOS_MODE: int,
                   FOS_value: float,
                   FOS_offset: float | dict[str, float]) -> float:
    """
    Work out the new FOS value (kcal/mol) for a single solvation group.

    Parameters
    ----------
    groupname : str
        Solvation group being updated (e.g. ``'ALA'``).

    original_value : str
        The FOS value for this group as written in the original parameter file.

    FOS_MODE : int
        1 (offset), 2 (absolute value), 3 (percentage) or 4 (MTFE file).

    FOS_value : float
        New absolute FOS value (kcal/mol). Only used in mode 2.

    FOS_offset : float or dict of str to float
        Offset (kcal/mol) added to the original value. A single float in
        modes 1 and 3, and a dictionary of group to offset in mode 4.

    Returns
    -------
    float
        The new FOS value in kcal/mol.

    Raises
    ------
    SSSException
        If the original value can't be read as a number, or the offset is the
        wrong type for the mode.

    """

    # absolute mode doesn't care what the original value was
    if FOS_MODE == FOS_MODE_VALUE:
        return FOS_value

    try:
        original = float(original_value)
    except ValueError:
        error_exit('Could not read the FOS value [%s] for group [%s] in the parameter file' % (original_value, groupname))

    if FOS_MODE == FOS_MODE_MTFE:
        if not isinstance(FOS_offset, dict):
            error_exit('MTFE mode requires a dictionary of offsets, one per solvation group')
        return original + FOS_offset[groupname]

    # offset and percentage modes apply the same offset to every group
    if isinstance(FOS_offset, dict):
        error_exit('FOS_MODE %i requires a single offset value, not a dictionary' % (FOS_MODE))
    return original + FOS_offset



## ******************************************************************
##
##
def rewire_parameter_lines(content: list[str],
                           residues: list[str],
                           FOS_MODE: int,
                           FOS_value: float,
                           FOS_offset: float | dict[str, float],
                           inname: str = '<input>') -> list[str]:
    """
    Function that takes the lines of an ABSINTH parameter file and returns a new set of lines in
    which the FOS value of each solvation group in ``residues`` has been updated. Nothing is
    written to disk, so this can be used (and tested) on its own.

    A FOS line is a line with exactly three whitespace-separated fields (once comments are
    removed) where the first field is ``fos``. Every other line is returned exactly as it was.
    Updated lines are written as ``fos <group> <value> # UPDATED by sss`` with the value given to
    ``configs.FOS_DECIMAL_PLACES`` decimal places.

    Parameters
    ----------
    content : list of str
        Lines of the original parameter file (as returned by ``readfile()``).

    residues : list of str
        Solvation groups whose FOS value should be updated.

    FOS_MODE : int
        1 (offset), 2 (absolute value), 3 (percentage) or 4 (MTFE file).

    FOS_value : float
        New absolute FOS value (kcal/mol), used in mode 2.

    FOS_offset : float or dict of str to float
        Offset (kcal/mol) used in modes 1, 3 (a single float) and 4 (a dictionary of group to
        offset).

    inname : str
        Name of the parameter file, only used in error messages.

    Returns
    -------
    list of str
        Lines of the updated parameter file (without the sss header).

    Raises
    ------
    SSSException
        If FOS_MODE isn't valid, or if any group in ``residues`` appears zero times or more than
        once in the parameter file.

    """

    if FOS_MODE not in [FOS_MODE_OFFSET, FOS_MODE_VALUE, FOS_MODE_PERCENTAGE, FOS_MODE_MTFE]:
        error_exit('Invalid FOS_MODE [%s] - must be one of 1 (offset), 2 (value), 3 (percentage) or 4 (MTFE file)' % (FOS_MODE))

    # define these for sanity checking once we're finished with the file..
    sanity_check = {}
    for i in residues:
        sanity_check[i] = 0

    new_content = []

    # for each line in the original ABSINTH parameter file...
    for line in content:

        # remove the comment and split the line by whitespace
        sl = _discard_comment(line).split()

        # if this isn't a FOS line for one of the groups we're changing keep it exactly as it was
        if len(sl) != 3 or sl[0].lower() != 'fos' or sl[1].upper().strip() not in sanity_check:
            new_content.append(line)
            continue

        groupname = sl[1].upper().strip()

        # make sure we don't find multiple copies of the same group
        if sanity_check[groupname] > 0:
            error_exit('\n\nError: Found two examples of residues [%s] in the parameter file [%s]' % (groupname, inname))
        sanity_check[groupname] = sanity_check[groupname] + 1

        # change the value using the appropriate approach depending on mode, and then
        # print that this has changed
        new_val = _new_fos_value(groupname, sl[2], FOS_MODE, FOS_value, FOS_offset)

        print("Updating residue %s from %s to %.*f" % (groupname, sl[2], configs.FOS_DECIMAL_PLACES, new_val))
        new_content.append("fos%s%s %.*f # UPDATED by sss \n" % (configs.SPACER_1, groupname, configs.FOS_DECIMAL_PLACES, new_val))

    # check every group we were asked to change was actually found
    missing = [i for i in sanity_check if sanity_check[i] == 0]
    if len(missing) > 0:
        error_exit('\n\nDid not find residue(s) %s in the parameter file [%s], exiting...' % (missing, inname))

    return new_content



## ******************************************************************
##
##
def update_ABSINTH_parameter_file(inname: str,
                                  outname: str,
                                  residues: list[str],
                                  FOS_MODE: int,
                                  FOS_value: float,
                                  FOS_offset: float | dict[str, float]) -> None:
    """
    Function that will update an ABSINTH parameter file with the new FOS values as defined in
    FOS_value or FOS_offset depending on FOS_MODE, and write the result to a new file.

    Every check is done BEFORE anything is written (see ``rewire_parameter_lines()``), so if
    something is wrong no output file is created, and an existing file is never touched. This also
    means it's safe for ``outname`` to be the same as ``inname``.

    Parameters
    ----------
    inname : str
        Path to the original ABSINTH parameter file.

    outname : str
        Path to write the updated parameter file to. Overwritten if it exists.

    residues : list of str
        Solvation groups whose FOS value should be updated.

    FOS_MODE : int
        1 (offset), 2 (absolute value), 3 (percentage) or 4 (MTFE file).

    FOS_value : float
        New absolute FOS value (kcal/mol), used in mode 2.

    FOS_offset : float or dict of str to float
        Offset (kcal/mol) used in modes 1, 3 (a single float) and 4 (a dictionary of group to
        offset).

    Raises
    ------
    SSSException
        If FOS_MODE isn't valid, or if any group in ``residues`` appears zero times or more than
        once in the parameter file.

    """

    # read in parameter file and build the new version in memory
    content = readfile(inname)
    new_content = rewire_parameter_lines(content, residues, FOS_MODE, FOS_value, FOS_offset, inname)

    # everything checked out, so now (and only now) write the new file
    with open(outname, 'w') as fh:
        fh.write("### This file was generated by sss version %s  on  %s \n \n" % (solutionspacescanner.__version__, strftime("%Y-%m-%d %H:%M:%S", gmtime())))
        if FOS_MODE == FOS_MODE_MTFE:
            fh.write("### Specifically, using input MTFE file\n")
        fh.writelines(new_content)

    print("")
    print("File [%s] written succesfully" % outname)
    print("")
    print("")
