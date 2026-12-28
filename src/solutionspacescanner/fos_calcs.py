from . import offset_calculator
from . import io_functions


# ******************************************************************
def compute_value_from_percentage(target_percentage: float,
                                  SG_count_dictionary: dict[str, int],
                                  updated_SGs_to_modify: list[str]) -> float:
    """
    Function that, given the solvation group composition of a sequence
    (``SG_count_dictionary``), the desired percentage change in W_solv^max
    (``target_percentage``, i.e. phi) and the set of groups that can be changed
    (``updated_SGs_to_modify``), determines the offset that should be evenly
    applied to each of those groups to achieve this percentage change. The
    actual work is done by ``offset_calculator.get_delta_percentage_W_solvmax()``.

    Parameters
    ----------
    target_percentage : float
        Target percentage change in W_solv^max (phi).

    SG_count_dictionary : dict of str to int
        Dictionary of solvation group to count for the sequence, as built by
        ``io_functions.identify_used_residues()``.

    updated_SGs_to_modify : list of str
        Solvation groups to apply the offset to.

    Returns
    -------
    float
        Offset (kcal/mol) to apply to each group in ``updated_SGs_to_modify``.

    """

    offset = offset_calculator.get_delta_percentage_W_solvmax(target_percentage, SG_count_dictionary, updated_SGs_to_modify)

    return offset


def get_explicit_phi(SG_count_dictionary: dict[str, int],
                     updated_SGs_to_modify: list[str],
                     offset_dict: float | dict[str, float]) -> list[float]:
    """
    Function that computes phi, the percentage change in W_solv^max, that a
    given offset (or set of offsets) causes for a sequence.

    Parameters
    ----------
    SG_count_dictionary : dict of str to int
        Dictionary of solvation group to count for the sequence, as built by
        ``io_functions.identify_used_residues()``.

    updated_SGs_to_modify : list of str
        Solvation groups the offset is applied to.

    offset_dict : float or dict of str to float
        Either a single offset (kcal/mol) applied to every group in
        ``updated_SGs_to_modify``, or a dictionary of group to offset, in which
        case EVERY group in ``SG_count_dictionary`` must be a key.

    Returns
    -------
    list of float
        Three-element list of [phi (%), W_solv^max without the offset
        (kcal/mol), W_solv^max with the offset (kcal/mol)].

    """

    wt_wsolvmax      =  offset_calculator.get_offset_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, 0)
    altered_wsolvmax =  offset_calculator.get_offset_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, offset_dict)
    phi = 100*( (altered_wsolvmax - wt_wsolvmax)/ wt_wsolvmax)

    return [phi, wt_wsolvmax, altered_wsolvmax]


def bonus_phi(SGs_to_modify: list[str], seq: str, FOS_offset: float | dict[str, float]) -> None:
    """
    Function that computes and prints a summary of how a set of FOS offsets
    changes W_solv^max (and hence phi) for a specific sequence. Nothing is
    returned - this is purely for reporting.

    Parameters
    ----------
    SGs_to_modify : list of str
        Solvation groups that are being changed. Any that aren't in the
        sequence are ignored (with a warning).

    seq : str
        Amino acid sequence (upper case one-letter codes).

    FOS_offset : float or dict of str to float
        Either a single offset (kcal/mol) applied to every group in
        ``SGs_to_modify``, or a dictionary of group to offset (as returned by
        ``io_functions.parse_mtfe_file()``).

    """

    (updated_SGs_to_modify, SG_count_dictionary) = io_functions.identify_used_residues(seq, SGs_to_modify)

    # compute the delta % W_{solv}^{max} based on
    output = get_explicit_phi(SG_count_dictionary, updated_SGs_to_modify, FOS_offset)

    print('+-------------------------------------------+')
    print('|     Summary of MTFE on W_solv^max         |')
    print('+-------------------------------------------+')
    print('')
    print("sss is changing the W_solv_max from %3.3f to %3.3f" % (output[1], output[2]))
    print("The associated percentage change in phi is:")
    print("\nDelta Phi: %1.3f %%\n" %(output[0]))
    print("This change is ONLY true given the the passed sequence:\n%s"%(seq))
    print('-------------------------------------------')
    print('')
