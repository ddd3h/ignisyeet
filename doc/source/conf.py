# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
# Sphinx configuration for the IgnisYeet documentation.

project = "IgnisYeet"
author = "西濱大将 (NISHIHAMA Daisuke)"
copyright = "2024-2026, 西濱大将 (NISHIHAMA Daisuke)"
release = "0.4.0"
language = "ja"

extensions = ["sphinx.ext.mathjax", "sphinxcontrib.bibtex", "sphinxext.opengraph"]
bibtex_bibfiles = ["references.bib"]
bibtex_default_style = "plain"
bibtex_reference_style = "author_year"
templates_path = ["_templates"]
# The website (web/) redirects the old page names to this manual (web/src/redirects.json).

numfig = True
numfig_format = {"figure": "図 %s", "table": "表 %s", "code-block": "リスト %s", "section": "%s 節"}
math_numfig = True
math_number_all = False
math_eqref_format = "式 ({number})"

mathjax3_config = {
    "tex": {
        "macros": {
            "bm": [r"\boldsymbol{#1}", 1],
            "dd": r"\mathrm{d}",
            "sgn": r"\operatorname{sgn}",
        }
    }
}

html_theme = "furo"
html_title = "IgnisYeet ドキュメント"
html_logo = "../IgnisYeet-logo.svg"
html_favicon = "_static/logo-mark.svg"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
# Furo's default sidebar plus a link back to the top page of the website under the product name.
html_sidebars = {
    "**": [
        "sidebar/scroll-start.html",
        "sidebar/brand.html",
        "sidebar/home.html",
        "sidebar/search.html",
        "sidebar/navigation.html",
        "sidebar/ethical-ads.html",
        "sidebar/scroll-end.html",
    ]
}
html_theme_options = {
    "source_repository": "https://github.com/ddd3h/ignisyeet",
    "source_branch": "main",
    "source_directory": "doc/source/",
    # Furo's dark text is dim on its near-black background; brighten each level.
    "dark_css_variables": {
        "color-foreground-primary": "#f4f5f6",
        "color-foreground-secondary": "#e2e4e7",
        "color-foreground-muted": "#9ea3a9",
    },
}

# Open Graph / Twitter card metadata for link previews (image: scripts/make_ogp.py)
ogp_site_url = "https://www.ddd3h.com/ignisyeet/docs/"
ogp_site_name = "IgnisYeet ドキュメント"
ogp_image = "_static/ogp.png"
ogp_image_alt = "IgnisYeet: CAD データからの空力推算と 6 自由度飛翔・落下分散解析"
ogp_type = "website"
ogp_social_cards = {"enable": False}
ogp_custom_meta_tags = ['<meta name="twitter:card" content="summary_large_image" />']

# PDF (make pdf): upLaTeX + jsbook. Figures are generated as both SVG (HTML) and PDF (LaTeX).
latex_engine = "uplatex"
latex_documents = [("index", "ignisyeet.tex", "IgnisYeet ドキュメント", author, "manual")]
# Cross-references in the PDF carry the section number and the page: Sphinx appends " (\autopageref*{label})"
# to every :ref: and :doc: link, and the preamble below prints it as "(<number>、p. <page>)".
latex_show_pagerefs = True
latex_elements = {
    "papersize": "a4paper",
    "pointsize": "11pt",
    "preamble": r"""
% Embed the Japanese fonts: map the default Mincho and Gothic of upLaTeX/dvipdfmx to the IPAex fonts.
\usepackage[ipaex]{pxchfon}
\usepackage{amsmath,amssymb,bm}
\newcommand{\dd}{\mathrm{d}}
\newcommand{\sgn}{\operatorname{sgn}}
\renewcommand{\bibname}{参考文献}
% :ref: links: "(section number、p. page)" instead of the default "(page N)".
\makeatletter
\DeclareRobustCommand*{\autopageref}{\@ifstar\IY@numpage\IY@numpage}
\newcommand*{\IY@numpage}[1]{\ref*{#1}、p.~\pageref*{#1}}
\makeatother
% The appendix chapter "参考文献" (references.rst) already gives the heading and the contents entry:
% list the entries without the extra \chapter* and contents line of the bibliography environment.
\makeatletter
\renewenvironment{sphinxthebibliography}[1]{%
  \list{\@biblabel{\@arabic\c@enumiv}}{\settowidth\labelwidth{\@biblabel{#1}}%
    \leftmargin\labelwidth\advance\leftmargin\labelsep\usecounter{enumiv}%
    \let\p@enumiv\@empty\renewcommand\theenumiv{\@arabic\c@enumiv}}%
  \sloppy\clubpenalty4000\@clubpenalty\clubpenalty\widowpenalty4000\sfcode`\.\@m}%
  {\def\@noitemerr{\@latex@warning{Empty `thebibliography' environment}}\endlist}
\makeatother
% A definition list in a table cell (the key cells of the configuration chapter) starts on the first line of the
% row: drop the list skips and the empty line that the cell label leaves in front of the list.
\usepackage{etoolbox}
\AtBeginEnvironment{description}{\ifinner\setlength{\topsep}{0pt}\setlength{\partopsep}{0pt}\setlength{\parsep}{0pt}\par\nointerlineskip\vskip-\baselineskip\fi}
% The key names in those cells may break after an underscore (wind.profile_mean_direction_deg is wider than the cell).
\makeatletter\AtBeginEnvironment{description}{\ifinner\let\IY@us\_\def\_{\IY@us\allowbreak}\fi}\makeatother
% :kbd: keys (the Enter key in the quickstart) are drawn as key caps.
\makeatletter
\protected\def\sphinxkeyboard#1{{\setlength{\fboxsep}{1.2pt}\setlength{\fboxrule}{0.5pt}\fcolorbox{black!50}{black!6}{\strut\,\textsf{\footnotesize\bfseries #1}\,}}}
\makeatother
""",
}
