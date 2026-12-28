The ``sss`` command
====================

Running ``sss --help`` gives::

    usage: sss [-h] [-f F] [-r R] [--fos_offset FOS_OFFSET]
               [--fos_value FOS_VALUE] [--fos_percentage FOS_PERCENTAGE]
               [--sequence SEQUENCE] [-o O] [--proline-pep]
               [--mtfe_file MTFE_FILE] [--version]

    Rewire the reference free energies of solvation (FOS) in an ABSINTH parameter
    file.

    options:
      -h, --help            show this help message and exit
      -f F                  Input parameter file (requires an ABSINTH parameter
                            file)
      -r R                  Residue string (format ALA_CYS_ASP_GLU etc.)
      --fos_offset FOS_OFFSET
                            Offset free energy of solvation (kcal/mol) being
                            applied to each residue
      --fos_value FOS_VALUE
                            Absolute value of the free energy of solvation
                            (kcal/mol) being applied to each residue
      --fos_percentage FOS_PERCENTAGE
                            A percentage as defined as phi (between -100 and +100)
                            value. If set MUST also provide a sequence
      --sequence SEQUENCE   Protein sequence used to calculate phi
      -o O                  Output filename (default: new_params.prm)
      --proline-pep         If included, proline backbone is altered like the
                            peptide backbone (default off)
      --mtfe_file MTFE_FILE
                            MTFE file that contains a mapping of residue to MTFE
                            and a scaling factor
      --version             Print the current version string

Every run needs an input file (``-f``), and EXACTLY ONE of ``--fos_offset``, ``--fos_value``, ``--fos_percentage`` and ``--mtfe_file``. All energies are in kcal/mol.

Options
********

``-f`` : **input parameter file**
    The ABSINTH parameter file to start from (e.g. ``abs3.2_opls.prm`` from CAMPARI). ``sss`` doesn't check this is a valid parameter file, but it does make sure every group it's asked to change appears in it exactly once. This file is only modified if you also pass it as ``-o``.

``-r`` : **residue string**
    The groups to change, as three-letter codes separated by underscores, e.g. ``ALA_CYS_ASP``. Order and case don't matter. See `Residue strings`_ below for the details. Not needed (and ignored) with ``--mtfe_file``.

``--fos_offset`` : **offset mode**
    Add this offset to the FOS of every group in the residue string. Positive makes solvation less favorable, negative makes it more favorable.

``--fos_value`` : **value mode**
    Set the FOS of every group in the residue string to this value.

``--fos_percentage`` : **percentage mode**
    Find the single offset that, applied to every group in the residue string, changes :math:`W^{max}_{solv}` of the sequence by this percentage (:math:`\phi`). Needs ``--sequence``. Only groups that are actually in the sequence get changed. See :doc:`theory` for how the offset is found.

``--mtfe_file`` : **MTFE file mode**
    Add a per-group offset defined in an MTFE file (see :doc:`mtfe_files`).

``--sequence``
    The amino acid sequence (one-letter codes, any case) you're going to simulate. Required for ``--fos_percentage``. With ``--fos_offset`` or ``--mtfe_file`` it's optional, and if you pass it ``sss`` prints the :math:`\phi` that the change corresponds to for this sequence.

``-o``
    Where to write the new parameter file (default ``new_params.prm``). An existing file is overwritten - but only once everything has been checked, so if something goes wrong nothing is written. It's fine for this to be the same as ``-f``.

``--proline-pep``
    By default ``PEP-BB`` only changes the non-proline backbone. With ``--proline-pep``, asking for ``PEP-BB`` also changes the proline backbone (``PEP_PRO_BB``) by the same amount. Has no effect without ``PEP-BB`` in the residue string, or in MTFE mode.

``--version``
    Print the version and release date.

If anything is wrong with the input, ``sss`` prints an error explaining what, and exits with status 1 (or 2 if an option's value isn't a number).

Residue strings
****************

A residue string is a set of three-letter codes joined by underscores. Valid codes are:

* The 19 standard amino acids other than glycine (``ALA``, ``CYS``, ... ``TYR``), each of which changes that amino acid's sidechain group.
* ``PEP-BB``, the peptide backbone (note the hyphen, since underscores separate the codes).
* ``PEP-PRO-BB``, the proline backbone.
* ``HIS``, ``HIE``, ``HID`` and ``HIP`` for histidine (see below).

A few things worth knowing:

* **Glycine.** Glycine has no sidechain, so its only solvation group is the backbone. Changing ``GLY`` would mean changing EVERY backbone, so it's ignored with a warning - use ``PEP-BB`` if that's really what you want.
* **Histidine.** ABSINTH has three histidine groups: ``HIE`` and ``HID`` (neutral) and ``HIP`` (charged). ``HIS`` is treated as ``HIE``, which is how CAMPARI represents neutral histidine. You can also pass ``HIE``, ``HID`` or ``HIP`` to change one specifically. When a sequence is used (e.g. in percentage mode), ``sss`` assumes EVERY histidine in it is whichever single histidine group you're changing, so passing more than one of them is an error if the sequence contains histidine.
* **Unrecognized codes** are skipped with a warning. If nothing valid is left, it's an error.

Examples
*********

.. code-block:: bash

    # make the charged residues 2 kcal/mol more favorably solvated
    sss -f abs3.2_opls.prm -r ASP_GLU_LYS_ARG --fos_offset -2 -o charged_minus2.prm

    # weaken backbone solvation (including the proline backbone) so that phi = -3 %
    sss -f abs3.2_opls.prm -r PEP-BB --proline-pep --fos_percentage -3 \
        --sequence MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP \
        -o backbone_minus3.prm

    # 1 M urea, and the phi it gives for this sequence
    sss -f abs3.2_opls.prm --mtfe_file 1MUREA.mtfe -o urea_1M.prm \
        --sequence MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGP
