.. _About:

Background
===========

**SolutionSpaceScanner** is a software tool for generating customized ABSINTH parameter files which can be used to carry out solution space scanning using the CAMPARI simulation engine. Specifically, this is achieved using the command-line tool ``sss``, an approach that was applied to study the solution-dependence of intrinsically disordered regions by `Alex S. Holehouse <https://www.holehouselab.com/>`_ and `Shahar Sukenik <https://www.sukeniklab.com/>`_ [1].


.. _ABSINTH:

The ABSINTH implicit solvent model
***********************************

`CAMPARI <http://campari.sourceforge.net/>`_ is an all-atom simulation engine that facilitates both Monte Carlo and molecular dynamics simulations [2]. CAMPARI provides the reference implementation for the ABSINTH implicit solvent model, a model in which peptide-solvent interactions are described using a direct mean-field interaction (DMFI) model [3]. The ABSINTH potential energy function (which we refer to as the Hamiltonian for convenience) defines the instantaneous potential energy of a given configuration - put simply, one can take a three-dimensional configuration of a protein, run it "through" the ABSINTH Hamiltonian, and obtain a value in kcal/mol that reflects the potential energy of that particular conformation.

The ABSINTH Hamiltonian is defined as:

.. math::

    E_{total}=W_{solv}+U_{LJ}+W_{el}+U_{corr}

Here the :math:`W_{solv}` term reflects the DMFI and provides the energetic contribution associated with the solvation of the set of chemical groups that exist in the polypeptide. The reference implementation of the ABSINTH model assumes the polypeptide is in an aqueous environment, and the energies associated with the DMFI are parameterized as such using experimentally measured values. However, these transfer free energies can be modified to reflect changes to the solution, allowing the 'chemical' nature of the underlying implicit solvent model to be changed in an arbitrary manner.

The expression above defines the general structure of the ABSINTH potential energy function. Each of these terms makes reference to a large number of parameters that specify the underlying molecular detail (ideal bond lengths, bond angles, partial charges, and group-wise reference free energies of solvation). These parameters are provided by an ABSINTH parameter file. If that parameter file is modulated then the underlying interactions that occur in ABSINTH simulations can be altered. The SolutionSpaceScanner package was developed to automate the modulation of the solvation parameters within an ABSINTH parameter file.


Solution space scanning
*************************

The intrinsic tunability built into the ABSINTH model allows us to modulate the underlying free energies of solvation for different groups, allowing us to create chemically distinct solution conditions. This lets us ask how different types of solution environments may influence the conformational biases associated with a given polypeptide. For example, we can make a solution in which the backbone-solvent interactions become much less favorable than they would otherwise be (a more positive reference free energy of solvation).

We proposed that the systematic variation of the solution environment could be used as a way to fundamentally alter the conformational behavior of intrinsically disordered proteins. In much the same way that saturation mutagenesis allows for the role of sequence on conformational behaviour to be interrogated via a "sequence space scan", varying the solution environment allows for a "solution space scan". This approach was leveraged to examine how distinct solutions influence the behaviour of different intrinsically disordered proteins [1,4].


.. _phi:

:math:`W^{max}_{solv}` and :math:`\phi`
****************************************

Changing the FOS of a group by a fixed amount has a very different overall effect on a protein depending on how many of that group the protein has. To compare solutions on an even footing we use the maximum solvation free energy, :math:`W^{max}_{solv}`, which is (roughly) the solvation free energy the protein would have if every group were fully exposed to solvent. ``sss`` calculates it as:

.. math::

    W^{max}_{solv} = \sum_{i}^{\textrm{sidechains}} \left(\textrm{FOS}_i + \delta_i\right)
    + \sum_{j}^{\textrm{non-Gly residues}} \left(\textrm{FOS}^{BB}_j + \delta^{BB}_j\right) \frac{\textrm{SASA}^{BB}_j}{\textrm{SASA}^{BB}_{Gly}}
    + n_{Gly} \left(\textrm{FOS}^{BB} + \delta^{BB}\right)

where:

* :math:`\textrm{FOS}_i` is the reference FOS of sidechain :math:`i`, and :math:`\delta_i` is the offset applied to it (zero if that group isn't being changed).
* :math:`\textrm{FOS}^{BB}_j` is the backbone FOS of residue :math:`j` - ``PEP_PRO_BB`` for proline and ``PEP_BB`` for everything else.
* Each backbone is scaled by its maximum solvent accessible surface area relative to that of glycine (:math:`\textrm{SASA}^{BB}_j / \textrm{SASA}^{BB}_{Gly}`), to account for the sidechain covering up part of the backbone. These values were measured from ACE-XX-NME dipeptides. Glycine has no sidechain, so its backbone is fully exposed and isn't scaled.

:math:`\phi` is then the percentage change in :math:`W^{max}_{solv}` caused by the offsets:

.. math::

    \phi = 100 \times \frac{W^{max}_{solv}(\delta) - W^{max}_{solv}(0)}{W^{max}_{solv}(0)}

:math:`W^{max}_{solv}` is negative for any real protein, so a negative offset (more favorable solvation) gives a positive :math:`\phi`, and a positive offset (less favorable solvation) gives a negative :math:`\phi`.

.. note::

    :math:`W^{max}_{solv}` is always calculated from the standard ABSINTH FOS values (those in ``abs3.2_opls.prm``), which are built into SolutionSpaceScanner. It does NOT read the FOS values from the parameter file passed with ``-f``, so if your starting file has different FOS values, :math:`\phi` is still reported relative to the standard ones.

How percentage mode picks an offset
************************************

In percentage mode ``sss`` looks for the single offset :math:`\delta` that, applied to every group in the residue string (and present in the sequence), gives the requested :math:`\phi`. It does this by stepping the offset away from zero in increments of 0.005 kcal/mol until :math:`\phi` passes the target, and then choosing whichever of the two offsets either side of the target gets closest to it. So the offset is always a multiple of 0.005 kcal/mol, and the :math:`\phi` you get can be slightly off the one you asked for (``sss`` prints both).

If the requested :math:`\phi` is less than half of what a single 0.005 kcal/mol step gives, the closest offset is zero. In that case ``sss`` warns you and applies no offset.

This means two different solutions can be - from the perspective of the whole molecule - equivalent, but *how* the change is distributed across groups can be very different. For a much more in-depth description please see the supplementary information in [1].


.. _how-to-cite:

How to cite
*************************
If you use the **SolutionSpaceScanner** code in your project please cite the original paper [1].

References
***********

[1] Holehouse, A.S., and Sukenik, S. (2020) Controlling Structural Bias in Intrinsically Disordered Proteins Using Solution Space Scanning, **J. Chem. Theory. Comp.** 16:1794-1805 (`Access article <https://pubs.acs.org/doi/pdf/10.1021/acs.jctc.9b00604>`_)

[2] Vitalis, A., and Pappu, R.V. (2009). Methods for Monte Carlo Simulations of Biomacromolecules. In Annual Reports in Computational Chemistry, R.A. Wheeler, ed. (Elsevier), pp. 49-76.

[3] Vitalis, A., and Pappu, R.V. (2009). ABSINTH: A new continuum solvation model for simulations of polypeptides in aqueous solutions. J. Comput. Chem. 30, 673-699.

[4] Moses D, Yu F, Ginell GM, Shamoon NM, Koenig PS, Holehouse AS, et al. Revealing the Hidden Sensitivity of Intrinsically Disordered Proteins to their Chemical Environment. J Phys Chem Lett. 2020;11: 10131-10136.
