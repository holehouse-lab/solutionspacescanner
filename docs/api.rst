Python API
===========

Everything ``sss`` does is also available from Python, which is handy for building whole solution space scans into a pipeline. Note these functions print the same messages ``sss`` does.

Example
********

This builds the same four parameter files as the scan in the :doc:`quickstart`:

.. code-block:: python

    import solutionspacescanner
    from solutionspacescanner import fos_calcs, io_functions, offset_calculator

    # the copy of abs3.2_opls.prm that ships with sss
    parameter_file = solutionspacescanner.get_data("abs3.2_opls.prm")

    # the sequence we're simulating, and the groups we want to change
    sequence = io_functions.sanitize_sequence("MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP")
    groups = io_functions.parse_residue_string("ALA_LEU_PEP-BB")

    # count every solvation group in the sequence (and drop any groups we asked
    # for that aren't actually in there)
    groups_in_sequence, counts = io_functions.identify_used_residues(sequence, groups)

    # W_solv^max (kcal/mol) in water, i.e. with no offset
    print(offset_calculator.get_offset_W_solv_max(counts, groups_in_sequence, 0))
    # -2020.4851350915544

    # phi (%) we'd get from making each group 1 kcal/mol less favorable
    phi, wt_W_solv_max, new_W_solv_max = fos_calcs.get_explicit_phi(counts, groups_in_sequence, 1.0)
    print(round(phi, 3))
    # -1.927

    # a small solution space scan: one parameter file per value of phi
    for target_phi in [-5, -2.5, 2.5, 5]:
        offset = offset_calculator.get_delta_percentage_W_solvmax(target_phi, counts, groups_in_sequence)
        io_functions.update_ABSINTH_parameter_file(
            parameter_file,
            f"p53_phi_{target_phi}.prm",
            groups_in_sequence,
            io_functions.FOS_MODE_PERCENTAGE,
            0.0,
            offset,
        )

Errors (e.g. an invalid sequence, or a group that isn't in the parameter file) raise ``solutionspacescanner.sssexception.SSSException``.

Reading input
**************

.. autofunction:: solutionspacescanner.io_functions.sanitize_sequence

.. autofunction:: solutionspacescanner.io_functions.parse_residue_string

.. autofunction:: solutionspacescanner.io_functions.identify_used_residues

.. autofunction:: solutionspacescanner.io_functions.parse_mtfe_file

Calculating W_solv^max and phi
*******************************

.. autofunction:: solutionspacescanner.offset_calculator.get_offset_W_solv_max

.. autofunction:: solutionspacescanner.fos_calcs.get_explicit_phi

.. autofunction:: solutionspacescanner.offset_calculator.get_delta_percentage_W_solvmax

Writing parameter files
************************

``FOS_MODE`` is one of ``io_functions.FOS_MODE_OFFSET`` (1), ``FOS_MODE_VALUE`` (2), ``FOS_MODE_PERCENTAGE`` (3) or ``FOS_MODE_MTFE`` (4).

.. autofunction:: solutionspacescanner.io_functions.update_ABSINTH_parameter_file

.. autofunction:: solutionspacescanner.io_functions.rewire_parameter_lines

Data files
***********

.. autofunction:: solutionspacescanner.get_data
