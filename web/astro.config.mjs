// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
// The IgnisYeet website (top page and R&D). The manual is built by Sphinx (doc/) and served under /docs/.
import { defineConfig } from "astro/config";

export default defineConfig({
  site: "https://www.ddd3h.com",
  base: "/ignisyeet",
  trailingSlash: "ignore",
  build: { format: "directory" },
});
