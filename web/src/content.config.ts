// R&D reports: web/src/content/research/<id>/meta.json, with paper.html and paper-ja.html from scripts/make_tr_page.py (a LaTeX paper) or scripts/make_typst_tr_page.py (a Typst paper).
import { defineCollection } from "astro:content";
import { glob } from "astro/loaders";
import { z } from "astro/zod";

const both = z.object({ en: z.string(), ja: z.string() });
const research = defineCollection({
  loader: glob({ pattern: "*/meta.json", base: "./src/content/research", generateId: ({ data }) => data.id as string }),
  schema: z.object({
    id: z.string(),
    year: z.number(),
    kind: both,
    title: both,
    authors: both,
    // one entry per author for the citation_author tags, family name first ("Nishihama, Daisuke");
    // without it the tag is made from authors.en (one person, "Given Family")
    citationAuthors: z.array(z.string()).optional(),
    date: both,
    publicationDate: z.string(),
    keywords: both,
    summary: z.string(),
    description: both,
    thumbnail: z.string(),
    pdf: both,
    bib: z.string(),
    bibtex: z.string(),
    citeText: both,
    shareTitle: z.string(),
  }),
});
export const collections = { research };
