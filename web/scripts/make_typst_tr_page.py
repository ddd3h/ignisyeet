# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Turn a Typst paper of a technical report (English or Japanese) into its R&D web page.

The outputs are committed, so the website build does not need this script.
Run it by hand from the repository root after a paper changes, once per language
(needs typst 0.15 with its HTML export, and pdftocairo):

    python3 web/scripts/make_typst_tr_page.py [--report IY-TR-2026-02] [--lang en|ja]

It reads research/<report>/paper/<lang>/paper.typ (with the files beside it) and writes, for --lang en (the default)
  web/src/content/research/<report>/paper.html     the table of contents and the paper body (HTML fragment, MathML, numbered)
  web/public/research/<report>/fig/<name>.svg      each figure of the paper (fig/<name>.pdf), as SVG
  web/public/research/<report>/<report>.pdf        the paper compiled from the same source
and for --lang ja
  web/src/content/research/<report>/paper-ja.html  the same for the Japanese paper
  web/public/research/<report>/fig/<name>-ja.svg   its figures, with their Japanese labels
  web/public/research/<report>/<report>-ja.pdf     the Japanese paper

The paper is compiled with --input web=1: it then leaves out its title block and its two columns, and writes the
abstract as a heading and a paragraph (the page shows the title itself). The HTML export of typst numbers the
headings, figures and tables but not the display equations, gives an id only to what has a label, and inlines the
figures; this script adds the equation numbers (1), (2), ... in the body and (A1), (A2), ... from the first appendix
on, an id to every heading, the table of contents, and links to the SVG figures.
"""

import argparse
import html as htmllib
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

WEB = Path(__file__).resolve().parent.parent
ROOT = WEB.parent

# What differs between the two pages. The Japanese page sits one directory lower (ja/), so its
# figures are one level up.
LANGS = {
    "en": {
        "html": "paper.html", "pdf": "{}.pdf", "svg": "{}.svg", "fig": "fig/",
        "abstract": "sec-abstract", "references": "References", "contents": "Contents",
        "appendix": re.compile(r"^Appendix ([A-Z])\.\s+(.*)$", re.S),
        "subappendix": re.compile(r"^([A-Z]\.\d+)\.\s+(.*)$", re.S),
    },
    "ja": {
        "html": "paper-ja.html", "pdf": "{}-ja.pdf", "svg": "{}-ja.svg", "fig": "../fig/",
        "abstract": "sec-abstract", "references": "参考文献", "contents": "目次",
        "appendix": re.compile(r"^付録 ([A-Z])　(.*)$", re.S),
        "subappendix": re.compile(r"^([A-Z]\.\d+)　(.*)$", re.S),
    },
}
SECTION = re.compile(r"^(\d+(?:\.\d+)*) (.*)$", re.S)
# A figure of the paper: the image it shows and its label (the id the HTML export gives the figure).
# Figures narrower than this (in pt) were drawn for one of the two columns of the PDF.
COLUMN_PT = 300
FIGURE = re.compile(r'#figure\(image\("fig/([^"]+)\.pdf".*?\)\s*<(fig-[a-z0-9-]+)>', re.S)


def typst(args, cwd):
    subprocess.run(["typst", "compile", "--root", ".", *args], cwd=cwd, check=True)


def heading_ids(body, text):
    """An id and a number span for every h2 and h3; the ids from labels are kept."""
    def heading(m):
        level, attrs, inner = m.group(1), m.group(2), m.group(3)
        plain = htmllib.unescape(re.sub(r"<[^>]+>", "", inner)).strip()
        number, title, slug = None, inner, None
        for pattern, kind in ((text["appendix"], "app"), (text["subappendix"], "app"), (SECTION, "sec")):
            hit = pattern.match(plain)
            if hit:
                number = hit.group(1)
                title = htmllib.escape(hit.group(2), quote=False)
                slug = f"{kind}-" + number.lower().replace(".", "" if kind == "app" else "-")
                break
        if number is None:
            slug = "references" if plain == text["references"] else text["abstract"]
        if 'id="' not in attrs:
            attrs = f' id="{slug}"' + attrs
        prefix = f'<span class="iy-secnum">{number}</span> ' if number else ""
        return f"<h{level}{attrs}>{prefix}{title}</h{level}>"

    return re.sub(r"<h([23])([^>]*)>(.*?)</h\1>", heading, body, flags=re.S)


def equation_numbers(body):
    """Number the display equations: (n) in the body, (An) from the first appendix heading on."""
    appendix = re.search(r'<h2 id="app-', body)
    start = appendix.start() if appendix else len(body)
    count = {"body": 0, "app": 0}

    def number(m):
        part = "app" if m.start() >= start else "body"
        count[part] += 1
        label = f"(A{count[part]})" if part == "app" else f"({count[part]})"
        ident = re.search(r' id="([^"]+)"', m.group(1))
        attrs = m.group(1).replace(ident.group(0), "") if ident else m.group(1)
        wrapper = f' id="{ident.group(1)}"' if ident else ""
        return (f'<div class="iy-eq"{wrapper}><math{attrs}>{m.group(2)}</math>'
                f'<span class="iy-eqnum">{label}</span></div>')

    body = re.sub(r'<math([^>]*display="block"[^>]*)>(.*?)</math>', number, body, flags=re.S)
    return body, count


def page_width_pt(pdf):
    info = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True, check=True).stdout
    return float(re.search(r"Page size:\s+([0-9.]+) x", info).group(1))


def figures(body, source, text, paper):
    """Point every figure at its SVG; the image of a figure is found from its label in the source.

    A figure drawn for one column of the PDF (narrower than COLUMN_PT) is shown narrower than the page column.
    """
    images = {label: name for name, label in FIGURE.findall(source)}
    seen = []

    def image(m):
        label = m.group(1)
        if label not in images:
            sys.exit(f"figure {label}: no image(\"fig/...pdf\") found for it in paper.typ")
        seen.append(label)
        src = text["fig"] + text["svg"].format(images[label])
        narrow = ' class="iy-fig-col"' if page_width_pt(paper / "fig" / f"{images[label]}.pdf") < COLUMN_PT else ""
        return f'<figure id="{label}"{narrow}><a href="{src}"><img loading="lazy" src="{src}" alt="" /></a>'

    body = re.sub(r'<figure id="(fig-[^"]+)"><img [^>]*>', image, body)
    if sorted(seen) != sorted(images) or "data:" in body:
        sys.exit(f"figures in the HTML {sorted(seen)} do not match the source {sorted(images)}")
    return body, images


def tables(body):
    """A table figure becomes a captioned table, as on the other report pages."""
    return re.sub(
        r'<figure id="(tab-[^"]+)"><figcaption>(.*?)</figcaption>\s*<table>(.*?)</table>\s*</figure>',
        r'<div id="\1" class="iy-table"><table><caption>\2</caption>\3</table></div>',
        body, flags=re.S,
    )


def references(body, text):
    m = re.search(r'<section role="doc-bibliography"[^>]*>\s*<h2>.*?</h2>\s*<ul[^>]*>(.*?)</ul>\s*</section>', body, re.S)
    entries = re.sub(r'<li id="([^"]+)">(.*?)</li>', r'<div id="\1" class="csl-entry" role="listitem">\2</div>\n', m.group(1), flags=re.S)
    refs = (f'<h2 id="references">{text["references"]}</h2>\n'
            f'<div id="refs" class="references csl-bib-body hanging-indent" role="list">\n{entries}</div>\n')
    return body[: m.start()] + refs + body[m.end():]


def contents(body, lang, text):
    """The table of contents: sections and subsections, linked to their headings."""
    items = []
    for m in re.finditer(r'<h([23]) id="([^"]*)"[^>]*>(.*?)</h\1>', body, re.S):
        number = re.search(r'<span class="iy-secnum">([^<]*)</span>', m.group(3))
        title = re.sub(r"<[^>]+>", "", re.sub(r'<span class="iy-secnum">[^<]*</span>', "", m.group(3))).strip()
        num = f'<span class="iy-secnum">{number.group(1)}</span>' if number else ""
        items.append(f'<li class="iy-toc-l{int(m.group(1)) - 1}"><a href="#{m.group(2)}">{num}{title}</a></li>')
    return (
        f'<nav class="iy-toc" aria-label="{text["contents"]}" lang="{lang}"><details open><summary>{text["contents"]}</summary>\n<ul>\n'
        + "\n".join(items)
        + "\n</ul></details></nav>\n"
    )


def convert(page, source, text, lang, paper):
    body = re.search(r"<body>(.*)</body>", page, re.S).group(1)
    body, images = figures(body, source, text, paper)
    body = tables(body)
    body = references(body, text)
    body = heading_ids(body, text)
    body, count = equation_numbers(body)
    # A link inside the paper (a section, figure, table or equation) looks like the other cross-references.
    body = re.sub(r'<a href="#((?:sec|app|fig|tab|eq)-[^"]+)">', r'<a href="#\1" class="iy-xref">', body)
    ids = set(re.findall(r' id="([^"]+)"', body))
    missing = sorted(set(re.findall(r'href="#([^"]+)"', body)) - ids)
    if missing:
        sys.exit(f"links to missing ids: {missing}")
    if len(ids) != len(re.findall(r' id="([^"]+)"', body)):
        sys.exit("duplicate ids in the page")
    body = re.sub(r"(</(?:p|h2|h3|figure|div|ol|ul)>)(?=<)", r"\1\n", body)
    page = contents(body, lang, text) + f'<article class="iy-paper" lang="{lang}">\n' + body + "</article>\n"
    return page, images, count


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--report", default="IY-TR-2026-02")
    ap.add_argument("--lang", choices=sorted(LANGS), default="en")
    args = ap.parse_args()
    lang, text, report = args.lang, LANGS[args.lang], args.report
    paper = ROOT / "research" / report / "paper" / lang
    out_source = WEB / "src" / "content" / "research" / report
    out_extra = WEB / "public" / "research" / report
    fig = out_extra / "fig"
    fig.mkdir(parents=True, exist_ok=True)
    out_source.mkdir(parents=True, exist_ok=True)
    source = (paper / "paper.typ").read_text()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        typst(["--features", "html", "--format", "html", "--input", "web=1", "paper.typ", str(work / "paper.html")], paper)
        typst(["paper.typ", str(work / "paper.pdf")], paper)
        page, images, count = convert((work / "paper.html").read_text(), source, text, lang, paper)
        shutil.copyfile(work / "paper.pdf", out_extra / text["pdf"].format(report))
    for name in sorted(set(images.values())):
        subprocess.run(["pdftocairo", "-svg", str(paper / "fig" / f"{name}.pdf"), str(fig / text["svg"].format(name))], check=True)
    (out_source / text["html"]).write_text(page)
    print(f"{lang}: {len(images)} figures, equations {count['body']} in the body and {count['app']} in the appendices")


if __name__ == "__main__":
    main()
