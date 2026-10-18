// Former URLs of the manual pages (at the site root) and the pages under docs/ that replace them.
// Paths are relative to the site base. scripts/check_site.py checks each target exists in the merged site.
import table from "./redirects.json";
export const redirects: Record<string, string> = table;
