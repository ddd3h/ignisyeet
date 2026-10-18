#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Write SITE/sitemap.xml for the merged website (scripts/build_site.sh).

    make_sitemap.py SITE

It lists the pages a visitor can land on: the HTML pages of the website and of the manual (docs/), and the PDFs of the
reports (research/). Left out are the redirect pages of the old manual URLs (they carry noindex), the manual's search
page and index, and the files of the search index and the themes.
"""
import sys
from pathlib import Path
from xml.sax.saxutils import escape

# The public address of the site: keep in step with web/astro.config.mjs (site, base) and doc/source/conf.py (ogp_site_url).
BASE = "https://www.ddd3h.com/ignisyeet/"
SKIP_DIRS = {"pagefind", "_static", "_sources", "_images", "_downloads", "_astro"}
SKIP_PAGES = {"search.html", "genindex.html", "404.html"}


def listed(site: Path, path: Path) -> bool:
    rel = path.relative_to(site)
    if any(part in SKIP_DIRS for part in rel.parts):
        return False
    if path.suffix == ".pdf":
        return rel.parts[0] == "research"
    if path.suffix != ".html" or path.name in SKIP_PAGES:
        return False
    return 'content="noindex"' not in path.read_text(errors="replace")[:4000]


def url(site: Path, path: Path) -> str:
    rel = path.relative_to(site).as_posix()
    if rel == "index.html":
        return BASE
    return BASE + (rel[: -len("index.html")] if rel.endswith("/index.html") else rel)


def main(argv: list[str]) -> int:
    site = Path(argv[0])
    urls = sorted({url(site, p) for p in site.rglob("*") if p.is_file() and listed(site, p)}, key=lambda u: (u != BASE, u))
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">']
    lines += [f"  <url><loc>{escape(u)}</loc></url>" for u in urls]
    lines.append("</urlset>")
    (site / "sitemap.xml").write_text("\n".join(lines) + "\n")
    print(f"sitemap: {len(urls)} URLs -> {site / 'sitemap.xml'}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
