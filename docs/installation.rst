Installation
=============

SolutionSpaceScanner needs Python 3.10 or newer, and has no other dependencies.

From PyPI
**********

.. code-block:: bash

    pip install solutionspacescanner

This installs the Python package and puts the ``sss`` command on your path. To check it worked:

.. code-block:: bash

    sss --version

From source
************

If you want the latest version, or want to work on the code:

.. code-block:: bash

    git clone https://github.com/holehouse-lab/solutionspacescanner.git
    cd solutionspacescanner

    # editable install, plus what you need to run the tests
    pip install -e ".[test]"

    # run the tests
    pytest

To build these docs locally:

.. code-block:: bash

    pip install -e ".[docs]"
    cd docs
    make html

    # then open _build/html/index.html in a browser

What you'll also need
**********************

``sss`` rewrites ABSINTH parameter files, so you'll need one to start from. These ship with `CAMPARI <http://campari.sourceforge.net/>`_ (look in the ``params/`` directory), and ``abs3.2_opls.prm`` is a good default. A copy of ``abs3.2_opls.prm`` also comes with SolutionSpaceScanner, which is handy for trying things out:

.. code-block:: bash

    # copy the bundled parameter file (and an example MTFE file) into the current directory
    python -c "import shutil, solutionspacescanner as s; shutil.copy(s.get_data('abs3.2_opls.prm'), '.'); shutil.copy(s.get_data('1MUREA.mtfe'), '.')"
