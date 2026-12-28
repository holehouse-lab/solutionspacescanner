## Changelog

* **0.2.0** (December 2026):
  * **Behavior-changing fixes:**
    * **Histidine was counted twice when calculating W_solv^max and phi.** If one of HIS/HIE/HID/HIP was in the residue string and the sequence contained histidine, each histidine was counted as that group AND as an extra HIE, with an extra backbone group on top. That made W_solv^max too negative by 16.23 kcal/mol per histidine (-10.3 for the phantom HIE sidechain, -5.93 for the phantom backbone), so for histidine-containing sequences percentage mode offsets were slightly off, as was the phi reported in every mode. This came in with 0.1.4 (before that, modifying histidine in a histidine-containing sequence was an error). For the p53 fragment + one-of-each sequence used in `cli_tests.sh`, W_solv^max goes from -2618.5 to -2602.2 kcal/mol, and the offset for `-r HIP_ALA --fos_percentage 3` from -27.030 to -26.870 kcal/mol. Sequences without histidine are unaffected.
    * **Rewired FOS values were rounded to 2 decimal places when written.** Percentage-mode offsets move in steps of 0.005 kcal/mol, so the written values could be up to 0.005 kcal/mol away from the offset `sss` reported (and the phi correspondingly off). Small MTFE offsets were partly or completely rounded away - with `SCALAR 1` the urea offsets for ALA, ASP and GLU vanished entirely. Values are now written to 5 decimal places, which keeps every percentage-mode offset and every MTFE offset (to 0.01 cal/mol with an integer SCALAR) exactly. CAMPARI reads these values in free format, so the extra precision is fine. Everything else in the written file is unchanged.
  * **Other fixes:**
    * **A failed write could delete the input parameter file.** If a group was missing from the parameter file `sss` deleted the output file, so with `-o` set to the same file as `-f` it deleted the INPUT file. A group appearing twice left a half-written output file behind. The new file is now built and checked in memory first and only written once everything checks out, so a failure never touches any file (and `-o` can safely be the same as `-f`).
    * Percentage mode crashed with an `IndexError` when the target was reached within one or two 0.005 kcal/mol steps (e.g. small percentages, or many groups being changed at once). It now picks the closest offset on the grid as normal. If the target is less than half a step, the closest offset is zero, so `sss` says so with a warning and applies no offset.
    * The "Offset of ... gives a percent of ..." line printed a positive phi for negative targets. Only the message was wrong - the offset and the "Delta Phi" summary were right.
    * Percentage mode now fails loudly rather than looping forever if phi doesn't increase as the offset becomes more negative (which shouldn't happen for any real sequence).
    * `configs.get_valid_one_letter_residues()` raised a `NameError`.
    * Removed `offset_calculator.get_mtfe_derived_W_solv_max()`, which was never called and couldn't run.
    * `identify_used_residues()` now raises an `SSSException` (rather than a `KeyError`) for invalid residues, and prints the "Assuming all HIS residues..." message once rather than once per histidine.
    * `parse_mtfe_file()` now warns about lines that aren't a name-value pair, rather than skipping them without a word.
    * **`sss`:** errors now end with a clean message and exit status 1, rather than a traceback. Non-numeric values for `--fos_offset`, `--fos_value` or `--fos_percentage` are rejected up front (exit status 2) - before, `--fos_value` and `--fos_percentage` crashed with a `ValueError`. Passing more than one mode now names the clashing flags, an unreadable `-f` or `--mtfe_file` gives a clear error, and passing `-r` alongside `--mtfe_file` now warns that `-r` is ignored.
  * **Packaging:**
    * Moved to a `pyproject.toml`-based build (setuptools + versioningit), replacing `setup.py`, `setup.cfg` and versioneer. The old versioneer setup no longer worked on Python 3.12+.
    * Moved the package into a src layout (`solutionspacescanner/` is now `src/solutionspacescanner/`). Import names are unchanged. Existing editable installs need re-running (`pip install -e .`).
    * `sss` is now an entry point (`solutionspacescanner.cli:main`) rather than a script, and can also be run as `python -m solutionspacescanner.cli`. The options are unchanged.
    * Requires Python 3.10 or newer. Dropped the `numpy` dependency, which was never used - `solutionspacescanner` now only needs the standard library.
    * Removed `solutionspacescanner.__git_revision__`. `__version__` and `release_date` are as before.
    * Added a `py.typed` marker. The command-line module is fully type-hinted, as are the functions documented in the API reference.
    * Replaced the Travis CI and AppVeyor configurations with a GitHub Actions workflow, and updated the Read the Docs configuration.
  * **Documentation:**
    * Rebuilt the docs: installation, quickstart (all four modes and a solution space scan), a full `sss` reference, the MTFE file format, background (including how W_solv^max and phi are calculated, and how percentage mode picks an offset), a Python API reference and this changelog. Every example has been run.
    * Moved `changelog.txt` to `changelog.md`.
  * **Tests:**
    * Added six test modules (123 new tests, 134 in total): `test_cli.py` (every `cli_tests.sh` scenario and every error path, through the command line), `test_parameter_file.py` (writing, precision, never leaving partial files), `test_offset_calculator.py` (W_solv^max by hand, percentage mode against the offsets 0.1.4 found for sequences without histidine, closest-grid-point and small-target behaviour), `test_residue_counting.py` (histidine counting), `test_configs.py` (lookup tables, and the built-in FOS values against `abs3.2_opls.prm`) and `test_version.py`. The original tests are unchanged.

* **0.1.4** (February 2021):
  * Fixed passing HIS/HIE/HID/HIP in a residue string, which failed loudly. One of HIS/HIE, HID or HIP can now be changed at a time (but no more than one).
  * Fixed an edge case where a sequence with no peptide backbone (PEP_BB) groups, i.e. a polyproline sequence, failed.

* **0.1.3** (February 2021):
  * Updated tests and docs.

* **0.1.2** (September 2020):
  * Fixed percentage mode stepping the wrong way when the previous offset on the grid was closer to the target, and print the offset and phi to 3 decimal places.

* **0.1.1** (September 2020):
  * Added `MANIFEST.in` so the data files are actually included in the package.

* **0.1.0** (February 2020):
  * Major update for the JCTC release.

* **Before the package** (pre-0.1.0, as a local script):
  * **May 2019:** Updated for Travis CI integration, and renamed `rewire_fos.py` to `sss.py` as the runner script.
  * **October 2018:** Fixed a bug in how the backbone is treated when checking for valid input, and a bug when residues weren't found in the sequence.
  * **September 2018 (version 1.1):** `rewire_fos` provides a simple command-line tool to automatically update the free energies of solvation (FOS) in an ABSINTH parameter file, and added the delta percentage W_solv^max mode.
  * **December 2017 (version 1.0):** Initial version (basically a simple local script, no delta percentage W_solv^max mode yet).
