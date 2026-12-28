## sss - a package for performing computational solution space scanning
##
## Written by Alex Holehouse
## Developed by Alex Holehouse and Shahar Sukenik
## See LICSENCE for copyright information
##
## offset_calculator.py
## Contains the functions that compute the maximal solvation free energy (W_solv^max)
## of a sequence, and that find the FOS offset needed to change it by a given percentage.
##
## See Holehouse & Sukenik, J. Chem. Theory Comput. 16, 1794-1805 (2020) for the
## definition of W_solv^max and phi.
##

from . import configs
from .io_functions import error_exit


## ...........................................................................
##
def get_offset_W_solv_max(
    SG_count_dictionary: dict[str, int],
    updated_SGs_to_modify: list[str],
    offset: float | dict[str, float],
) -> float:
    """
    Function that computes the maximal solvation free energy (W_solv^max, in
    kcal/mol) of a protein, given the number of each solvation group (SG) in it,
    the set of SGs to change, and the offset applied to those SGs.

    W_solv^max is the sum of the reference free energies of solvation (FOS) of
    every SG in the protein, where each backbone group is scaled down by how
    much of it a sidechain covers up. Some details on how this is done:

    (1) Backbone FOS values are corrected for the presence of a sidechain by
        multiplying them by the ratio of that residue's backbone SASA to the
        backbone SASA of glycine (see ``configs.SASA_MAX``). We DON'T correct the
        sidechain for the presence of the backbone - we assume that's a minor
        contribution.

    (2) The peptide backbone is dealt with explicitly by counting the number of
        proline and non-proline residues and then calculating the backbone
        contribution accordingly. Because glycine has no sidechain SG, the number
        of glycines is the TOTAL number of PEP_BB groups minus the number of
        non-proline sidechain SGs. Glycine backbones are fully exposed, so they
        get no correction.

    Parameters
    ----------
    SG_count_dictionary : dict of str to int
        Dictionary where key-value pairs are solvation group and the number of
        times that group appears in the protein (as built by
        ``io_functions.identify_used_residues()``).

    updated_SGs_to_modify : list of str
        Non-redundant list of SGs to apply the offset to. This should be a
        subset of the SGs in ``SG_count_dictionary``.

    offset : float or dict of str to float
        Offset (kcal/mol) added to the FOS of each SG in
        ``updated_SGs_to_modify``. Either a single value applied to every SG, OR
        a dictionary that maps SG to offset - in which case EVERY SG in
        ``SG_count_dictionary`` must be a key in the dictionary.

    Returns
    -------
    float
        W_solv^max of the protein in kcal/mol.

    """
    max_fos = 0.0
    non_gly = 0

    # for each solvation group in the protein
    for SG in SG_count_dictionary:

        # allows this function to take offset as EITHER
        # a fixed value or a dictionary of values
        if isinstance(offset, dict):
            local_offset = offset[SG]
        else:
            local_offset = offset

        # .......................................................................................
        # FIRST compute sidechain contribution

        # we deal with non-proline backbones explicitly below, while proline backbone is dealt with
        # alongside the proline sidechain
        if SG == 'PEP_BB' or SG == 'PEP_PRO_BB':
            continue

        # if that group is in the set to modify (note that this includes proline sidechain here)
        if SG in updated_SGs_to_modify:
            max_fos = max_fos + SG_count_dictionary[SG]*(configs.FOS_baseline[SG] + local_offset)
        else:
            max_fos = max_fos + SG_count_dictionary[SG]*(configs.FOS_baseline[SG])

        # .......................................................................................
        # backbone for non-glycines

        # compute a correction factor - this is the SASA of the backbone of the SG of interest
        # divided by the SASA of a GLY backbone residue
        BB_correction_factor = (configs.SASA_MAX[SG][1]/configs.SASA_MAX['GLY'][1]) # BB correction for presence of sidechain

        # PROLINE
        # if we found a proline... rest of this is about proline backbone stuff
        if SG == 'PRO':

            # update offset IF a variable offset was provided (if not stick with fixed value)
            if isinstance(offset, dict):
                local_offset = offset['PEP_PRO_BB']

            # if we are meant to updated PEP_PRO_BB...
            if 'PEP_PRO_BB' in updated_SGs_to_modify:
                max_fos = max_fos + SG_count_dictionary['PEP_PRO_BB']*(configs.FOS_baseline['PEP_PRO_BB'] + local_offset)*BB_correction_factor
            else:
                max_fos = max_fos + SG_count_dictionary['PEP_PRO_BB']*(configs.FOS_baseline['PEP_PRO_BB'])*BB_correction_factor

        # NON PROLINE
        # else we found a non-proline residue which must have a backbone residue
        else:

            non_gly = non_gly + SG_count_dictionary[SG]

            # update offset IF a variable offset was provided
            if isinstance(offset, dict):
                local_offset = offset['PEP_BB']

            # if we are meant to updated PEP_BB - note, both of these compuet the addition to max_fos based on
            # (1) number of residues we're on (SG), multiplied by the FOS_baseline value with/without offset
            # multiplied by the BB_correction factor
            if 'PEP_BB' in updated_SGs_to_modify:
                max_fos = max_fos + SG_count_dictionary[SG]*(configs.FOS_baseline['PEP_BB'] + local_offset)*BB_correction_factor
            else:
                max_fos = max_fos + SG_count_dictionary[SG]*(configs.FOS_baseline['PEP_BB'])*BB_correction_factor

    # .......................................................................................
    # glycine
    # finally we deal with glycine - note the 'IF' statement here handles the edge case
    # where there are no PEP_BB groups at all (i.e. a polyproline sequence)
    if 'PEP_BB' in SG_count_dictionary:
        ngly = SG_count_dictionary['PEP_BB'] - non_gly

        if isinstance(offset, dict):
            local_offset = offset['PEP_BB']
        else:
            local_offset = offset

        # note no BB_correction_factor because glycine BB are fully exposed by definition
        if 'PEP_BB' in updated_SGs_to_modify:
            max_fos = max_fos + ngly*(configs.FOS_baseline['PEP_BB']+local_offset)
        else:
            max_fos = max_fos + ngly*(configs.FOS_baseline['PEP_BB'])

    return max_fos


## ...........................................................................
##
def _percentage_change_in_W_solv_max(
    SG_count_dictionary: dict[str, int],
    updated_SGs_to_modify: list[str],
    offset: float,
    wt_W_solv_max: float,
) -> float:
    """
    Function that computes the percentage change in W_solv^max (i.e. phi) when
    a fixed offset is applied to every SG in ``updated_SGs_to_modify``.

    Parameters
    ----------
    SG_count_dictionary : dict of str to int
        Dictionary of solvation group to count for the sequence.

    updated_SGs_to_modify : list of str
        SGs the offset is applied to.

    offset : float
        Offset (kcal/mol) applied to the FOS of each SG being modified.

    wt_W_solv_max : float
        W_solv^max (kcal/mol) of the sequence with no offset applied.

    Returns
    -------
    float
        phi, i.e. 100 * (W_solv^max(offset) - W_solv^max(0)) / W_solv^max(0).

    """
    altered_W_solv_max = get_offset_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, offset)
    return 100*( (altered_W_solv_max - wt_W_solv_max)/wt_W_solv_max)


## ...........................................................................
##
def get_delta_percentage_W_solvmax(
    target_percentage: float,
    SG_count_dictionary: dict[str, int],
    updated_SGs_to_modify: list[str],
) -> float:
    """
    Function that finds the fixed FOS offset that, when applied to every SG in
    ``updated_SGs_to_modify``, changes W_solv^max of the sequence by (as close as
    possible to) ``target_percentage`` percent. This percentage change is phi in
    Holehouse & Sukenik (2020).

    The offset is found by a grid search: we step the offset away from zero in
    increments of ``configs.W_SOLV_MAX_OFFSET_RESOLUTION`` (0.005 kcal/mol)
    until phi reaches the target, and then pick whichever of the two offsets
    that straddle the target gets closest to it. This means the returned offset
    is always a multiple of 0.005 kcal/mol.

    Some things worth knowing:

    * If the target is less than half of the phi a single step gives, the
      closest offset on the grid is zero. In that case a warning is printed
      and 0 is returned.

    * W_solv^max is negative for any real sequence, so making the FOS more
      negative makes phi more positive. If phi doesn't increase with a negative
      offset (which would mean the search never finishes) we exit with an error.

    Parameters
    ----------
    target_percentage : float
        Target percentage change in W_solv^max (phi). Can be positive or
        negative.

    SG_count_dictionary : dict of str to int
        Already parsed dictionary that contains key:value pairs of solvation
        group and count for the sequence.

    updated_SGs_to_modify : list of str
        List of SGs to apply the offset to. This should be a subset of the
        SGs in ``SG_count_dictionary``.

    Returns
    -------
    float
        Offset (kcal/mol) to apply to the FOS of each SG in
        ``updated_SGs_to_modify``.

    Raises
    ------
    SSSException
        If phi doesn't increase as the offset becomes more negative.

    """

    if target_percentage == 0:
        print("No offset required (target percentage change = 0)")
        return 0.0

    print("Input percentage: %3.3f " % target_percentage)

    resolution = configs.W_SOLV_MAX_OFFSET_RESOLUTION

    # first compute the W_{solv}^{max} for the sequence under aqueous
    # conditions
    wt_W_solv_max = get_offset_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, 0)

    # phi is an odd function of the offset, so we always search with a negative offset
    # (which gives a positive phi) and flip the sign at the end if needed
    if target_percentage < 0:
        PC = -1
    else:
        PC = 1
    target_percentage = abs(target_percentage)

    # trajectory holds phi at each offset we visit, in order. It starts with phi at
    # offset = 0 (which is 0 by definition) so there's always a previous value to
    # compare against, however few steps the search takes.
    trajectory = [0.0]
    offset = -resolution
    delta_percentage_W_solv_max = _percentage_change_in_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, offset, wt_W_solv_max)
    trajectory.append(delta_percentage_W_solv_max)

    # the search below only ends if phi increases as the offset goes down - check that up front
    # so a weird input fails loudly rather than looping forever
    if delta_percentage_W_solv_max <= 0:
        error_exit('A negative offset of %3.3f kcal/mol gave a phi of %3.3f %% (W_solv^max = %5.1f kcal/mol). '
                   'Phi should increase as the offset becomes more negative, so the target percentage '
                   'cannot be found' % (offset, delta_percentage_W_solv_max, wt_W_solv_max))

    while delta_percentage_W_solv_max < target_percentage:
        offset = offset - resolution
        delta_percentage_W_solv_max = _percentage_change_in_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, offset, wt_W_solv_max)
        trajectory.append(delta_percentage_W_solv_max)

    # check which of the two values that straddle the boundary is closest and choose the best of the
    # two. trajectory[-1] is phi at the current offset and trajectory[-2] is phi one step back
    # (i.e. at offset + resolution)
    if abs(trajectory[-2]-target_percentage) < abs(delta_percentage_W_solv_max - target_percentage):

        # the + here means IF we find that the penultimate delta_percentage_W_solv_max is better we
        # step back one grid point
        offset = offset + resolution
        delta_percentage_W_solv_max = trajectory[-2]

    # if we have a negative we are reducing the RFOS
    if PC < 0:
        offset = -offset
        delta_percentage_W_solv_max = -delta_percentage_W_solv_max

    # if stepping back took us all the way back to zero the requested change is too small to
    # make on this grid, so say so loudly (and tidy up the -0.0 the sign flip can give)
    if offset == 0:
        offset = 0.0
        delta_percentage_W_solv_max = 0.0
        print('[WARNING]: The requested change in phi (%1.3f %%) is less than half of the smallest possible step '
              '(a single %1.3f kcal/mol step gives %1.3f %%), so no offset is being applied'
              % (PC*target_percentage, resolution, PC*trajectory[1]))

    print("Offset of %4.3f to groups %s gives a percent of %1.3f (original = %5.1f kcal/mol, rewired = %5.1f kcal/mol) " %(offset, updated_SGs_to_modify, delta_percentage_W_solv_max, wt_W_solv_max, get_offset_W_solv_max(SG_count_dictionary, updated_SGs_to_modify, offset)))

    return offset
