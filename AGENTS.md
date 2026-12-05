# Working with the ZOOM tutorial

This repository, `ShuyangNie/ZOOM`, publishes the Read the Docs tutorial. Its
historical `zoom/` and `paper/` directories are not the current analysis package.
Install analysis code from `https://github.com/SpaTrek/ZOOM`.

For an analysis request, use the canonical
[ZOOM Agent Skill](https://github.com/SpaTrek/ZOOM/tree/main/skills/zoom-analysis)
and its linked references. The skill belongs in the analysis repository;
`docs/agent.rst` provides the user-facing entry point without duplicating it.

Write concise academic English. Keep the tutorial's FG2 example at 14 fixed
components and negative-pole 35-gene scoring. Distinguish it from the paper's
archived 30-gene FG2 settings and the analysis README's ΔMT example. Document
actual API behavior and verified input requirements; examples must not imply
that external data, registration or unexecuted analyses are already available.

Use `docs/API_REVISION` and `docs/install_api.py` to import the pinned analysis
API during Sphinx builds. Do not add this repository root to the Python import
path: that would generate documentation from the historical package.

Build from this repository root in a dedicated Python 3.11 environment:

```bash
python -m venv .venv
.venv/bin/python -m pip install -r docs/requirements.txt
.venv/bin/python docs/install_api.py
.venv/bin/python -m sphinx -W --keep-going -b html docs docs/_build/html
```

Read the Docs and GitHub Actions use the same strict build. Research data are
not downloaded or analyzed by documentation builds. Preserve the existing
Read the Docs repository connection and keep downloads/outputs outside Git.
