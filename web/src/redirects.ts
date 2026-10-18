// Old URLs of the manual (it was served at the site root before it moved to /docs/) and their pages now.
// Paths are relative to the site base. scripts/check_site.py checks each target exists in the merged site.
import table from "./redirects.json";
export const redirects: Record<string, string> = table;
