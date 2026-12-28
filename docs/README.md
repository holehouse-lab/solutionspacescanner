# Compiling SolutionSpaceScanner's Documentation

The docs for this project are built with [Sphinx](http://www.sphinx-doc.org/en/master/) using the Read the Docs theme. To compile them, first install the package with its docs dependencies from the repository root:

```bash
pip install -e ".[docs]"
```

Then use the `Makefile` in this directory to compile static HTML pages:

```bash
make html
```

The compiled docs will be in `_build/html/` and can be viewed by opening `_build/html/index.html` in a browser.

The changelog page pulls in `../changelog.md` directly, so there's only one copy of the changelog to keep up to date.
