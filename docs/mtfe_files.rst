MTFE files
===========

An MTFE file holds a transfer free energy (from water into a co-solute) for every solvation group, which ``sss`` turns into a separate offset for each group. This is how you program a specific co-solute into a parameter file, as opposed to applying the same change to a set of groups. Pass one to ``sss`` with ``--mtfe_file``.

Format
*******

An MTFE file is a plain text file of ``<name> <value>`` pairs, one per line, separated by whitespace. Anything after a ``#`` is a comment. Values are in **cal/mol/residue** (not kcal!). Here's an example:

.. code-block:: text

    #
    # Units in in cal/mol/res
    # Note scalar here is 5
    # These are comments that are ignored when the file is processed

    SCALAR  5
    ALA  0
    CYS  0
    ASP  0
    GLU  0
    PHE  -200   # you can also write comments inline
    HIS  -100
    ILE  0
    LYS  0
    LEU  0
    MET  0
    ASN  0
    PRO  0
    GLN  0
    ARG  0
    SER  0
    THR  0
    VAL  0
    TRP  -200
    TYR  -200
    PEP_BB  -50
    PEP_PRO_BB  -30

The rules:

* EVERY one of these 22 names must be defined, exactly once: ``SCALAR``, the 19 amino acids other than glycine (with ``HIS`` for histidine), ``PEP_BB`` (the backbone) and ``PEP_PRO_BB`` (the proline backbone). Note these use underscores, unlike the ``PEP-BB`` used in residue strings.
* A missing name, a duplicated name, or a value that isn't a number is an error.
* Names that aren't in the list (e.g. ``HIE``) are skipped with a message - which then usually means a required name is missing.
* Lines that aren't a name-value pair are skipped with a warning.

The SCALAR
***********

The offset applied to each group is ``value * SCALAR / 1000`` kcal/mol, so ``SCALAR`` is just a fixed multiplier on every value. It's there to calibrate experimental MTFE values against ABSINTH. For example, when calibrating against urea, we found we needed a multiplier for helicity to respond appropriately to changes in urea concentration. Assuming a linear scaling, 1 M = ``SCALAR 7``, 2 M = ``SCALAR 14``, 3 M = ``SCALAR 21`` and so on.

Histidine
**********

The MTFE file gives one value for ``HIS``. In MTFE mode, ``sss`` applies it to ``HIE`` (the group CAMPARI uses for neutral histidine), and leaves ``HID`` and ``HIP`` in the parameter file as they were.

The 1 M urea file
******************

SolutionSpaceScanner ships with ``1MUREA.mtfe``, which holds the urea MTFE values from Bolen with ``SCALAR 7`` (i.e. 1 M urea). To get a copy:

.. code-block:: bash

    python -c "import shutil, solutionspacescanner as s; shutil.copy(s.get_data('1MUREA.mtfe'), '.')"

and then, for example, for 2 M urea just change the ``SCALAR`` line to ``SCALAR 14``.
