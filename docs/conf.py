import os
import sys
from pathlib import Path
from importlib.util import find_spec
import sphinx_rtd_theme

# Import the installed, pinned analysis package rather than the historical
# source retained in this separate documentation repository.
docs_root = Path(__file__).resolve().parent
repository_root = docs_root.parent
sys.path[:] = [
    entry for entry in sys.path
    if Path(entry or os.curdir).resolve() != repository_root
]
api_spec = find_spec("zoom")
if (api_spec is None or api_spec.origin is None or
        Path(api_spec.origin).resolve().is_relative_to(repository_root / "zoom")):
    raise RuntimeError("Install the reference API with: python docs/install_api.py")
api_revision = (docs_root / "API_REVISION").read_text().strip()

project = 'ZOOM'
copyright = '2025–2026, Shuyang Nie'
author = 'Shuyang Nie'
release = '0.0.1'

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.napoleon',
    'sphinx.ext.autosummary',
    'sphinx.ext.viewcode',
    'sphinx.ext.doctest',
    'sphinx.ext.intersphinx',
    'sphinx.ext.mathjax',
    'sphinxarg.ext'
]

# Generate API pages from the installed reference package.
autosummary_generate = True
autosummary_generate_overwrite = False
autodoc_default_options = {'members': True, 'inherited-members': True}
autoclass_content = "class"
templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']

html_theme = 'sphinx_rtd_theme'
html_logo = 'logo.png'
html_baseurl = os.environ.get('READTHEDOCS_CANONICAL_URL', 'https://zoom-tutorial.readthedocs.io/en/latest/')
html_context = {
    'display_github': True,
    'github_user': 'ShuyangNie',
    'github_repo': 'ZOOM',
    'github_version': 'main',
    'conf_py_path': '/docs/',
}
rst_epilog = f"\n.. |api_revision| replace:: ``{api_revision}``\n"

html_theme_options = {
    'collapse_navigation': False,
    'sticky_navigation': True,
    'navigation_depth': 4,
    'includehidden': True,
    'titles_only': False
}

html_static_path = []

pygments_style = 'sphinx'

html_sidebars = {
    '**': [
        'relations.html',  # needs 'show_related': True theme option to display
        'searchbox.html',
    ]
}

numfig = True
numfig_secnum_depth = 1

autodoc_mock_imports = [
    "numpy", "pandas", "sklearn", "anndata",
    "scanpy", "statsmodels", "nibabel", "scipy",
    "abagen", "neuromaps", "joblib", "tqdm",
    "gseapy"
]
