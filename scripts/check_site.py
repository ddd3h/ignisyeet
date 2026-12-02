#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Check the merged website (scripts/build_site.sh).

    check_site.py SITE REDIRECTS_JSON               redirect pages and internal links
    check_site.py --collisions DIST REDIRECTS_JSON  an old URL that is also a page of the website

Exits with status 1 and lists the problems if there are any.
"""
import json
import re
import sys
from pathlib import Path
from urllib.parse import unquote

BASE = "/ignisyeet/"
LINK = re.compile(r'(?:href|src)="([^"]*)"')


def target(site: Path, page: Path, url: str) -> Path | None:
    """The file a link points to, or None if the link is not checked."""
    url = url.split("#", 1)[0].split("?", 1)[0]
    if not url or re.match(r"^[a-z][a-z0-9+.-]*:", url) or url.startswith("//"):
        return None
    if url.startswith("/"):
        if not url.startswith(BASE) or url.startswith(BASE + "pagefind/"):
            return None
        path = site / unquote(url[len(BASE):])
    else:
        path = page.parent / unquote(url)
    return path / "index.html" if url.endswith("/") or path.is_dir() else path


def check(site: Path, redirects: dict[str, str]) -> list[str]:
    problems = []
    for old, new in redirects.items():
        if not (site / old).is_file():
            problems.append(f"redirect page missing: {old}")
        if not (site / new.split("#", 1)[0]).is_file():
            problems.append(f"redirect target missing: {old} -> {new}")
    for page in sorted(site.rglob("*.html")):
        for url in LINK.findall(page.read_text(errors="replace")):
            path = target(site, page, url)
            if path is not None and not path.exists():
                problems.append(f"broken link: {page.relative_to(site)} -> {url}")
    return problems


def collisions(dist: Path, redirects: dict[str, str]) -> list[str]:
    """An old URL whose file in the website's output is not the redirect page."""
    return [f"old URL is also a page of the website: {old}" for old in redirects
            if (dist / old).is_file() and 'http-equiv="refresh"' not in (dist / old).read_text(errors="replace")]


def main(argv: list[str]) -> int:
    if argv[:1] == ["--collisions"]:
        problems = collisions(Path(argv[1]), json.loads(Path(argv[2]).read_text()))
    else:
        problems = check(Path(argv[0]), json.loads(Path(argv[1]).read_text()))
    for p in problems:
        print(p, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
