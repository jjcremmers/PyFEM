# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

import os
import sys
sys.path.insert(0, os.path.abspath('../'))
# Local Sphinx extensions (pyfem-parameters: parameter tables from the code).
sys.path.insert(0, os.path.abspath('_ext'))

from pyfem import __version__

# Auto-generate API documentation
def run_apidoc(_):
    from sphinx.ext.apidoc import main
    import os
    here = os.path.abspath(os.path.dirname(__file__))
    module = os.path.join(here, "..", "pyfem")
    output = os.path.join(here, "_api")
    if not os.path.exists(output):
        os.makedirs(output)
    main(['-f', '-e', '-M', '-o', output, module])

def setup(app):
    # API generation is disabled temporarily. Re-enable this connection when
    # the generated API chapter is ready to be included again.
    pass

project = 'PyFEM'
copyright = '2026, Joris Remmers'
author = 'Joris Remmers'
version = __version__
release = __version__

# Use index.md as master document (MyST)
master_doc = 'index'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc',    # Automatically include docstrings
    'sphinx.ext.viewcode',   # Add links to source code
    'sphinx.ext.napoleon',   # Support for NumPy/Google-style docstrings
    'sphinx_rtd_theme',      # Use the Read the Docs theme
    'sphinx.ext.mathjax',
    'myst_parser',            # Support for Markdown files
    'pyfem_parameters',       # Parameter tables from the declarations (_ext)
]

# Enable dollar-delimited inline and display mathematics in Markdown files,
# for example ``$x$`` and ``$$x^2$$``.  The explicit ``{math}`` directive
# remains available for multiline equations.
myst_enable_extensions = [
    'dollarmath',
]

templates_path = ['_templates']
# home.md is a symbolic link to index.md; building it twice would number
# every chapter twice.
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store', 'home.md']

autodoc_default_flags = ['members', 'undoc-members', 'private-members']
add_module_names = False
autodoc_member_order = 'bysource'


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

html_theme = 'sphinx_rtd_theme'
html_static_path = ['_static']
html_logo = "_static/pyfem_logo.png"
html_favicon = "_static/pyfem.ico"
html_css_files = ["custom.css"]
html_sidebars = {
    '**': [
        'searchbox.html',
        'home-link.html',
        'globaltoc.html',
        'relations.html',
        'sourcelink.html',
    ],
}
html_theme_options = {
    # As in the Dawn manual: chapters, their sections and their pages in the
    # menu (depth 4), expanding only the branch of the current page.
    'collapse_navigation': True,
    'navigation_depth': 4,
}

# -- Options for LaTeX output ------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-latex-output

# API docstrings use Unicode mathematical symbols (for example ε, γ, and
# superscript/subscript characters).  XeLaTeX handles these directly, while
# pdfLaTeX stops at the first unsupported character.
latex_engine = 'xelatex'
# Copied into the LaTeX build folder, for the title page.
latex_additional_files = ['_static/pyfem_logo.png']
# xindy is not available in all TeX installations; makeindex is sufficient
# for the generated API index and is included in the standard distribution.
latex_use_xindy = False

latex_elements = {
    'papersize': 'a4paper',
    'pointsize': '11pt',
    'preamble': r'''
        \usepackage{bookmark}
        \setcounter{secnumdepth}{2}
        % Include chapters, sections, and subsections in the table of contents.
        % LaTeX numbers chapters as level 0, so level 2 is the third visible level.
        \setcounter{tocdepth}{2}
    ''',
    'maketitle': r'''
        \begin{titlepage}
            \centering
            \vspace*{1.5cm}
            \includegraphics[width=0.55\textwidth]{pyfem_logo.png}
            \vspace{2cm}

            {\Huge\normalfont PyFEM Documentation\par}
            \vspace{1cm}
            {\Large\normalfont Joris Remmers\par}
            \vspace{0.5cm}
            % \py@release is "Version <version>", the version given with
            % -D release=... (tools/build_pdf.sh: latest or the release).
            \makeatletter{\large\normalfont \py@release\par}\makeatother
            \vfill
            {\large\normalfont \today\par}
        \end{titlepage}
    ''',
    'releasename': 'Version',
    'figure_align': 'htbp',
}

latex_documents = [
    ('index', 'PyFEM.tex', 'PyFEM Documentation',
     'Joris Remmers', 'manual'),
]

# Ensure LaTeX handles chapters properly
latex_toplevel_sectioning = 'chapter'

html_extra_path = ['../CONTRIBUTING.md']
