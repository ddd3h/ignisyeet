// The layout of the IgnisYeet technical reports (the same as IY-TR-2026-01, whose LaTeX class labreport.cls
// came from this layout): on page 1 a masthead with the logo, "IgnisYeet" and the kind, date and number of
// the report, and a notice at the foot; on the other pages a running head and the page number. iy-front is
// the title block: title, authors, contact lines and a shaded box with the abstract and the keywords.
// The logo ignisyeet-logo.pdf sits beside this file.
#let accent = rgb("#1f5f8b")
#let dark = rgb("#0f3b5c")
#let side = 52pt
#let width = 595.28pt - 2 * side

// The page: masthead, running head and footer. kind, date and report-id go to the right of the masthead.
#let iy-page(kind: none, date: none, report-id: none, short-title: [], notice: none, body) = {
  let sep = [ #h(0.15em)·#h(0.15em) ]
  let meta = (kind, date, report-id).filter(x => x != none).map(x => upper[#x]).join(sep)
  let wordmark = text(size: 12pt, weight: "bold", fill: dark, tracking: 0.3pt, "IgnisYeet")
  let brand = box(image("ignisyeet-logo.pdf", height: 18pt)) + h(6pt) + box(baseline: -3pt, wordmark)
  set page(
    paper: "a4",
    margin: (top: 61pt, bottom: 52pt, x: side),
    header-ascent: 14pt,
    footer-descent: 7pt,
    background: context if counter(page).get().first() == 1 {
      place(top + left, dx: side, dy: 27pt, block(width: width, {
        block(height: 18pt, grid(columns: (1fr, auto), rows: 18pt, align: (left + horizon, right + horizon),
          brand, move(dy: 2.5pt, text(size: 7.6pt, tracking: 0.9pt, meta))))
        v(5pt)
        line(length: 100%, stroke: 0.6pt + dark)
      }))
    },
    header: context if counter(page).get().first() > 1 {
      set text(size: 7.6pt)
      grid(columns: (1fr, auto), align: (left + bottom, right + bottom),
        text(tracking: 0.9pt, weight: "bold", fill: dark, "IGNISYEET"),
        text(size: 9pt, style: "italic", short-title))
      v(3pt)
      line(length: 100%, stroke: 0.4pt + dark)
    },
    footer: context {
      let n = counter(page).get().first()
      if n == 1 {
        if notice != none {
          set text(size: 7.6pt)
          set par(first-line-indent: 0pt, justify: false, leading: 2pt)
          line(length: 100%, stroke: 0.5pt + accent)
          v(4pt)
          notice
        }
      } else {
        v(12pt)
        align(center, text(size: 8.6pt, str(n)))
      }
    },
  )
  body
}

// The title block, across the page. label-font: the font of the labels of the abstract box (the Japanese
// paper gives its gothic); title-font: the font of the title (none: the body font).
#let iy-front(
  title: [],
  subtitle: none,
  title-font: none,
  authors: [],
  contact: (),
  abstract-label: [ABSTRACT],
  abstract: [],
  keywords-label: [KEYWORDS],
  keywords: (),
  label-font: none,
  label-tracking: (2pt, 1pt),
) = {
  set par(first-line-indent: 0pt, justify: false)
  let label(size, tracking, body) = {
    let t = text(size: size, weight: "bold", fill: accent, tracking: tracking, body)
    if label-font != none { text(font: label-font, t) } else { t }
  }
  v(4pt)
  {
    set par(leading: 5pt, linebreaks: "simple")
    let t = text(size: 22pt, weight: "bold", title)
    if title-font != none { text(font: title-font, t) } else { t }
  }
  if subtitle != none {
    v(8pt)
    text(size: 10pt, subtitle)
  }
  v(16pt)
  { set par(leading: 4pt); text(size: 12.5pt, authors) }
  if contact.len() > 0 {
    v(9pt)
    set text(size: 8.8pt)
    set par(leading: 2pt)
    contact.join(linebreak())
  }
  v(18pt)
  block(width: 100%, fill: accent.lighten(93%), stroke: (left: 2pt + accent), inset: (x: 14pt, y: 12pt), {
    label(10pt, label-tracking.at(0), abstract-label)
    v(5pt)
    { set par(justify: true); abstract }
    if keywords.len() > 0 {
      v(8pt)
      set text(size: 8.8pt)
      // the label in its own column, so that wrapped keywords align under the first one; each "·" is glued to
      // the keyword before it
      grid(columns: (auto, 1fr), column-gutter: 0.7em,
        label(8.8pt, label-tracking.at(1), keywords-label),
        keywords.enumerate().map(((i, k)) => box(k + if i < keywords.len() - 1 [~·])).join([ ]))
    }
  })
  v(22pt)
}
