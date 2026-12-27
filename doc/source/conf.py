# Configuration file for the Sphinx documentation builder.
#
# This file only contains a selection of the most common options. For a full
# list see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.

import json
import os
import re
import sys
from pathlib import Path

import sphinx_rtd_theme
sys.path.insert(0, os.path.abspath('../..'))

from comch import __version__

# -- Project information -----------------------------------------------------

project = 'ComCH'
copyright = '2020, Anibal M. Medina-Mardones'
author = 'Anibal M. Medina-Mardones'

# The full version, including alpha/beta/rc tags
release = __version__

# -- General configuration ---------------------------------------------------

# Add any Sphinx extension module names here, as strings. They can be
# extensions coming with Sphinx (named 'sphinx.ext.*') or your custom
# ones.
extensions = [
    'myst_nb',
    'sphinx.ext.autodoc',
    'sphinx.ext.autosummary',
    # 'numpydoc',
    'sphinx.ext.viewcode',
    'sphinx.ext.doctest',
    'sphinx.ext.intersphinx',
    # 'sphinx.ext.imgconverter',
    # 'sphinx_issues',
    'sphinx_rtd_theme',
    'sphinx.ext.napoleon'
    # 'custom_references_resolver' # custom for sklearn, not sure what it does
]

# Add any paths that contain templates here, relative to this directory.
templates_path = ['_templates']

# generate autosummary even if no references
autosummary_generate = True

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = []

# If true, '()' will be appended to :func: etc. cross-reference text.
add_function_parentheses = False

# If true, the current module name will be prepended to all description
# unit titles (such as .. function::).
# add_module_names = True

# If true, sectionauthor and moduleauthor directives will be shown in the
# output. They are ignored by default.
# show_authors = False

# The name of the Pygments (syntax highlighting) style to use.
pygments_style = 'sphinx'

# A list of ignored prefixes for module index sorting.
# modindex_common_prefix = []

# -- Notebooks ---------------------------------------------------------------

# The notebooks are executed at every build, and an error in one of them makes
# the build fail. Outputs stored in the files are not used.
nb_execution_mode = 'force'
nb_execution_raise_on_error = True
nb_execution_timeout = 600
nb_execution_show_tb = True
# The kernels recorded in the notebooks are local names of their authors.
nb_kernel_rgx_aliases = {'.*': 'python3'}
nb_merge_streams = True

myst_enable_extensions = ['amsmath', 'dollarmath']


def copy_notebooks():
    """Copy the notebooks of the repository next to `notebooks/index.rst`.

    Sphinx only reads files in its source directory. In the copies a link to
    Binder is added below the title, and the links to anchors of the same
    notebook are written in HTML, since MyST can take them to other pages.
    """
    root = Path(__file__).resolve().parents[2]
    binder = ('https://mybinder.org/v2/gh/ammedmar/comch/master'
              '?urlpath=lab/tree/notebooks/')

    for path in sorted((root / 'notebooks').glob('*.ipynb')):
        notebook = json.loads(path.read_text(encoding='utf-8'))
        cells = [cell for cell in notebook['cells']
                 if cell['cell_type'] == 'markdown']
        texts = [''.join(cell['source']) for cell in cells]

        anchors = set(re.findall(r'<a name="([^"]+)"></a>', ''.join(texts)))
        links = set(re.findall(r'\]\(#([^)]+)\)', ''.join(texts)))
        if links - anchors:
            raise ValueError(f'{path}: links to missing anchors: '
                             f'{sorted(links - anchors)}')

        for cell, text in zip(cells, texts):
            cell['source'] = re.sub(
                r'\[(\[[^][]*\]|[^][]*)\]\(#([^)]+)\)',
                r'<a href="#\2">\1</a>', text)
        link = f'[Run this notebook interactively in Binder]({binder}{path.name})'
        cells[0]['source'] = re.sub(
            r'^# .*$', lambda title: f'{title[0]}\n\n{link}',
            cells[0]['source'], count=1, flags=re.MULTILINE)

        target = root / 'doc' / 'source' / 'notebooks' / path.name
        target.write_text(json.dumps(notebook), encoding='utf-8')


copy_notebooks()

# -- Options for HTML output -------------------------------------------------

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.

html_theme = "sphinx_rtd_theme"
html_theme_options = {
    'collapse_navigation': False,
    'sticky_navigation': True,
    'logo_only': True,
}

html_static_path = ['_static']
html_css_files = ['notebooks.css']

# autodoc options
autodoc_default_options = {
    'members': True,
    'member-order': 'bysource',
    'special-members': True,
    'undoc-members': True,
    'exclude-members': '__weakref__, __dict__, __module__, __hash__, __str__, '
                       '__annotate_func__, __annotations_cache__, '
                       '__firstlineno__, __static_attributes__'
}


def setup(app):
    # The navigation contains a formula, so every page needs MathJax.
    app.set_html_assets_policy('always')
