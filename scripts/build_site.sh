#!/usr/bin/env bash
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
# Build the website: the manual (doc/, Sphinx) under docs/ and the top page and R&D (web/, Astro) at the root,
# checked and indexed for search (Pagefind). Output: site/ (served at https://www.ddd3h.com/ignisyeet/).
# Set SKIP_DOC=1 to reuse an existing doc/build/html (the figures and example results take long to build).
set -euo pipefail
cd "$(dirname "$0")/.."

if [ -z "${SKIP_DOC:-}" ]; then
  make -C doc html
fi
[ -f doc/build/html/index.html ] || { echo "build_site: doc/build/html is missing; run make -C doc html" >&2; exit 1; }

npm --prefix web ci
npm --prefix web run build

if [ -e web/dist/docs ]; then
  echo "build_site: web/dist/docs exists; docs/ is reserved for the manual" >&2
  exit 1
fi
python3 scripts/check_site.py --collisions web/dist web/src/redirects.json

rm -rf site
cp -r web/dist site
cp -r doc/build/html site/docs

python3 scripts/check_site.py site web/src/redirects.json
python3 scripts/make_sitemap.py site
# The search covers the pages that mark their body with data-pagefind-body (web/src/layouts/Base.astro and the manual's
# _templates/page.html); the redirect pages and Sphinx's index pages are left out.
npx --prefix web pagefind --site site
echo "build_site: site/index.html"
