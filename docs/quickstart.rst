Quickstart
===========

This page walks through the four ways ``sss`` can change an ABSINTH parameter file. Every example uses the copy of ``abs3.2_opls.prm`` that ships with SolutionSpaceScanner, so if you want to follow along, grab it (and an example MTFE file) first:

.. code-block:: bash

    python -c "import shutil, solutionspacescanner as s; shutil.copy(s.get_data('abs3.2_opls.prm'), '.'); shutil.copy(s.get_data('1MUREA.mtfe'), '.')"

The general pattern is always the same: pass the parameter file to start from (``-f``), the groups to change (``-r``), ONE way of changing them, and the file to write (``-o``, which defaults to ``new_params.prm``). The input file is left alone, unless you point ``-o`` at it.

1. Offset mode
***************

``--fos_offset`` adds a fixed offset (in kcal/mol) to the FOS of every group in the residue string. A positive offset makes solvation less favorable, so this makes the aliphatic hydrophobes more hydrophobic:

.. code-block:: bash

    sss -f abs3.2_opls.prm --fos_offset 1.0 -r ALA_LEU_VAL_ILE_MET

which prints::

    ------------------------------------------------
      SolutionSpaceScanner (sss) version [0.2.0] (December 2026)
    ------------------------------------------------
    Using FOS offset mode. Each residue will have an offset of 1.00000 applied
    Updating residue ALA from 1.9 to 2.90000
    Updating residue VAL from 2.0 to 3.00000
    Updating residue LEU from 2.3 to 3.30000
    Updating residue ILE from 2.2 to 3.20000
    Updating residue MET from -1.4 to -0.40000

    File [new_params.prm] written succesfully

and in ``new_params.prm`` those five lines are now::

    fos              ALA 2.90000 # UPDATED by sss
    fos              VAL 3.00000 # UPDATED by sss
    fos              LEU 3.30000 # UPDATED by sss
    fos              ILE 3.20000 # UPDATED by sss
    fos              MET -0.40000 # UPDATED by sss

Everything else in the file is exactly as it was (apart from a header line at the top saying which version of ``sss`` wrote it, and when).

2. Value mode
**************

``--fos_value`` sets every group in the residue string to the same absolute FOS value (in kcal/mol):

.. code-block:: bash

    # set the tryptophan sidechain to -5 kcal/mol
    sss -f abs3.2_opls.prm --fos_value -5 -r TRP -o trp_minus5.prm

3. Percentage mode
*******************

``--fos_percentage`` is the mode used in the paper. Rather than picking an offset yourself, you say how much you want the protein's *overall* maximum solvation free energy (:math:`W^{max}_{solv}`) to change, as a percentage. That percentage is called :math:`\phi`, and because :math:`W^{max}_{solv}` depends on the amino acids present, you also need to pass the sequence you're going to simulate:

.. code-block:: bash

    sss -f abs3.2_opls.prm -r ALA_LEU_PEP-BB --fos_percentage 5 \
        --sequence MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP \
        -o p53_plus5.prm

``sss`` finds the single offset that, applied to every group in the residue string, changes :math:`W^{max}_{solv}` by as close to 5% as it can get::

    Input percentage: 5.000
    Offset of -2.595 to groups ['ALA', 'LEU', 'PEP_BB'] gives a percent of 5.000 (original = -2020.5 kcal/mol, rewired = -2121.5 kcal/mol)
    ...
    Using FOS percentage value. Each residue will have an offset of -2.59500.
    Updating residue ALA from 1.9 to -0.69500
    Updating residue LEU from 2.3 to -0.29500
    Updating residue PEP_BB from -10.1 to -12.69500

:math:`W^{max}_{solv}` is negative, so a positive :math:`\phi` means more favorable solvation (a negative offset), and a negative :math:`\phi` means less favorable solvation (a positive offset). Note the offset is only applied to groups that are actually in the sequence. See :doc:`theory` for how all this is calculated.

4. MTFE file mode
******************

``--mtfe_file`` applies a different offset to every group, as defined in an MTFE file (see :doc:`mtfe_files`). ``1MUREA.mtfe`` holds the transfer free energies for 1 M urea, so this programs 1 M urea into the parameter file:

.. code-block:: bash

    sss -f abs3.2_opls.prm --mtfe_file 1MUREA.mtfe -o urea_1M.prm

In this mode every group gets its own offset from the MTFE file, so ``-r`` isn't needed (and is ignored if you pass it). If you also pass ``--sequence``, ``sss`` reports the :math:`\phi` that this solution corresponds to for that sequence:

.. code-block:: bash

    sss -f abs3.2_opls.prm --mtfe_file 1MUREA.mtfe -o urea_1M.prm \
        --sequence MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP

which includes::

    Delta Phi: 1.084 %

A solution space scan
**********************

A solution space scan is just a set of these files, one per solution. For example, to scan :math:`\phi` for the aliphatic residues and the backbone:

.. code-block:: bash

    for phi in -5 -2.5 2.5 5; do
        sss -f abs3.2_opls.prm -r ALA_LEU_PEP-BB --fos_percentage $phi \
            --sequence MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP \
            -o p53_phi_${phi}.prm
    done

You'd then run one CAMPARI simulation with each of the four parameter files. You can do the same thing from Python too - see :doc:`api`.
