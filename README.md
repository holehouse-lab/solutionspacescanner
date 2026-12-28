SolutionSpaceScanner
==============================
[//]: # (Badges)
[![tests](https://github.com/holehouse-lab/solutionspacescanner/actions/workflows/tests.yml/badge.svg)](https://github.com/holehouse-lab/solutionspacescanner/actions/workflows/tests.yml)
[![Documentation Status](https://readthedocs.org/projects/solutionspacescanner/badge/?version=latest)](https://solutionspacescanner.readthedocs.io/en/latest/?badge=latest)
[![PyPI version](https://badge.fury.io/py/solutionspacescanner.svg)](https://badge.fury.io/py/solutionspacescanner)



**SolutionSpaceScanner** is a Python package implemented to generate ABSINTH parameter files that can be used for running solution space scanning simulations.

**SolutionSpaceScanner** accompanies the paper [Controlling Structural Bias in Intrinsically Disordered Proteins Using Solution Space Scanning](https://pubs.acs.org/doi/pdf/10.1021/acs.jctc.9b00604) (Holehouse & Sukenik JCTC).

**SolutionSpaceScanner** was developed by the [Holehouse](http://holehouselab.com) and [Sukenik](http://sukeniklab.com) labs.

### Installation

	pip install solutionspacescanner

This gives you the `sss` command-line tool. For example, to make the aliphatic residues 1 kcal/mol less favorably solvated:

	sss -f abs3.2_opls.prm -r ALA_LEU_VAL_ILE_MET --fos_offset 1.0 -o hydrophobic_plus1.prm

To install from source (with the test dependencies) and run the tests:

	git clone https://github.com/holehouse-lab/solutionspacescanner.git
	cd solutionspacescanner
	pip install -e ".[test]"
	pytest

### Documentation
Documentation (installation and usage) can [be found here](https://solutionspacescanner.readthedocs.io/en/latest/index.html). See [changelog.md](changelog.md) for what's changed between versions.


### References
Holehouse, A. S. & Sukenik, S. Controlling Structural Bias in Intrinsically Disordered Proteins Using Solution Space Scanning. J. Chem. Theory Comput. 16, 1794–1805 (2020).

### Copyright

Copyright (c) 2017-2026, Alex S. Holehouse & Shahar Sukenik


#### Acknowledgements

Project based on the
[Computational Molecular Science Python Cookiecutter](https://github.com/molssi/cookiecutter-cms) version 1.0. The development of **SolutionSpaceScanner** was supported by the [Molecular Sciences Software Insitute (MOLSSI)](https://molssi.org).
