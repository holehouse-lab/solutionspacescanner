SolutionSpaceScanner - a tool for titrating in solution space
===============================================================

**SolutionSpaceScanner** lets you systematically change the reference free energies of solvation (FOS) in the ABSINTH implicit solvent model. That way you can program distinct types of solution into an ABSINTH parameter file, and then simulate a protein in each of them with `CAMPARI <http://campari.sourceforge.net/>`_.

The package comes with a command-line tool, ``sss``, that takes an existing ABSINTH parameter file and writes a new one with the FOS values you want. For example, to make the aliphatic residues 1 kcal/mol less favorably solvated:

.. code-block:: bash

    sss -f abs3.2_opls.prm -r ALA_LEU_VAL_ILE_MET --fos_offset 1.0 -o hydrophobic_plus1.prm

New here? Start with :doc:`installation` and then the :doc:`quickstart`. For the ideas behind it all, see :doc:`theory`.

This approach (and the code) accompanies the paper "*Controlling Structural Bias in Intrinsically Disordered Proteins Using Solution Space Scanning*" by `Alex S. Holehouse <https://www.holehouselab.com/>`_ and `Shahar Sukenik <https://www.sukeniklab.com/>`_ (J. Chem. Theory Comput. 2020). If you use it, please cite that paper (see :ref:`how-to-cite`)!

SolutionSpaceScanner was developed by the `Holehouse Lab at Washington University in St. Louis <http://www.holehouselab.com/>`_ and the `Sukenik Lab at UC Merced <http://www.sukeniklab.com/>`_. Questions, bugs or ideas? Open an issue on the `GitHub page <https://github.com/holehouse-lab/solutionspacescanner>`_.

SolutionSpaceScanner is licensed under the GNU Lesser General Public License v3. For more information see `here <https://github.com/holehouse-lab/solutionspacescanner/blob/master/LICENSE>`_.

.. toctree::
   :maxdepth: 2
   :caption: Contents

   installation
   quickstart
   cli
   mtfe_files
   theory
   api
   changelog
