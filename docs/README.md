
Documentation maintenance
=========================

This directory publishes https://zoom-tutorial.readthedocs.io/en/latest/ from
the `main` branch of `ShuyangNie/ZOOM`. The current analysis package is maintained
in `SpaTrek/ZOOM`; keep user installation examples pointed at that repository.

Build in a dedicated Python 3.11 environment:

```bash
python -m venv .venv
.venv/bin/python -m pip install -r docs/requirements.txt
.venv/bin/python docs/install_api.py
.venv/bin/python -m sphinx -W --keep-going -b html docs docs/_build/html
```

`API_REVISION` pins the analysis commit used by autodoc. `install_api.py` installs
that package without its scientific dependencies; Sphinx mocks those imports.
This is a documentation environment, not an analysis environment. `conf.py`
excludes the historical repository root from API imports. When documenting new
package changes, update the revision and validate the resulting signatures and
examples against that analysis version.

GitHub Actions and `.readthedocs.yaml` use the same requirements, reference API
installer and warning-as-error build. Research datasets are not downloaded or
analyzed during documentation builds. A successful build checks documentation
structure and API imports; numerical validation belongs to the analysis package.
