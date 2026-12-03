# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2024-2026 西濱大将 (NISHIHAMA Daisuke)
"""Draw the 1200 x 630 Open Graph image of each R&D report (web/public/research/<id>/ogp.png).

The card shows the report number and kind, the Japanese and the English title, the authors and the date, all from
web/src/content/research/<id>/meta.json; the English and the Japanese page of the report share it. The images are
committed, so the website build does not need this script. Run it by hand from the repository root after a report is
added or its title or authors change (needs inkscape, fontconfig and Pillow):

    uv run --project doc python web/scripts/make_tr_ogp.py [--report IY-TR-2026-02]

Without --report it draws every report. The colours and the logo are those of the site's image (make_ogp.py).
"""

import argparse
import json
import re
import subprocess
import tempfile
from pathlib import Path

from PIL import Image, ImageDraw, ImageFilter, ImageFont

WEB = Path(__file__).resolve().parent.parent
CONTENT = WEB / "src" / "content" / "research"
PUBLIC = WEB / "public" / "research"
W, H = 1200, 630
X0, X1 = 72, W - 72
BG, INK, INK2, INK3, ACCENT = (20, 21, 25), (246, 243, 236), (196, 193, 185), (150, 148, 141), (255, 122, 69)


def font_file(pattern: str) -> str:
    """The font file fontconfig picks for a pattern such as "Inter:bold"."""
    return subprocess.run(["fc-match", "-f", "%{file}", pattern], check=True, capture_output=True, text=True).stdout


JP_BOLD = font_file("Noto Sans CJK JP:bold")
LATIN_BOLD = font_file("Inter:bold")
LATIN_MEDIUM = font_file("Inter:medium")
LATIN_REGULAR = font_file("Inter:regular")
MONO = font_file("DejaVu Sans Mono")

# a line may not start with these (they stay with the character before them)
NO_START = set("、。，．・：；？！）」』】〕ー〜%")


def tokens(text: str) -> list[str]:
    """Units a line may break between, close to Japanese phrases: a Latin word or number, a run of katakana or of
    kanji, each with the hiragana after it (okurigana and particles, also across a space after a Latin word), a
    kanji run with the katakana right after it (飛行シミュレータ), a space, one other character."""
    out: list[str] = []
    for m in re.finditer(r"[A-Za-z0-9][A-Za-z0-9.\-–:]*|[\u30A0-\u30FF]+|[\u4E00-\u9FFF々]+|[\u3040-\u309F]+|\s+|.", text):
        t = m.group(0)
        if re.fullmatch(r"[\u3040-\u309F]+", t) and out:
            if out[-1].isspace() and len(out) > 1:
                t = out.pop() + t
            out[-1] += t
        elif re.fullmatch(r"[\u30A0-\u30FF]+", t) and out and re.search(r"[\u4E00-\u9FFF々]$", out[-1]):
            out[-1] += t
        elif t in NO_START and out:
            out[-1] += t
        else:
            out.append(t)
    return out


def wrap(text: str, font: ImageFont.FreeTypeFont, width: int) -> list[str]:
    lines, line = [], ""
    for t in tokens(text):
        if line and font.getlength(line + t) > width:
            lines.append(line.rstrip())
            line = t.lstrip()
        else:
            line += t
    if line.strip():
        lines.append(line.rstrip())
    return lines


def balanced(text: str, font: ImageFont.FreeTypeFont, width: int) -> list[str]:
    """The lines of the narrowest width that still gives as few lines as the full width (lines of similar length)."""
    n = len(wrap(text, font, width))
    lo, hi = width // 2, width
    while hi - lo > 2:
        mid = (lo + hi) // 2
        if len(wrap(text, font, mid)) <= n:
            hi = mid
        else:
            lo = mid
    return wrap(text, font, hi)


def fit(text: str, path: str, sizes: range, width: int, max_lines: int) -> tuple[ImageFont.FreeTypeFont, list[str]]:
    """The largest size of the range at which the text takes the fewest lines (at most max_lines)."""
    for n in range(1, max_lines + 1):
        for size in sizes:
            font = ImageFont.truetype(path, size)
            if len(wrap(text, font, width)) <= n:
                return font, balanced(text, font, width)
    raise SystemExit(f"title does not fit in {max_lines} lines: {text}")


def logo_mark(size: int) -> Image.Image:
    with tempfile.TemporaryDirectory() as tmp:
        png = Path(tmp) / "mark.png"
        subprocess.run(["inkscape", str(WEB / "public" / "landing" / "logo-mark.svg"), "--export-type=png",
                        f"--export-filename={png}", "-w", str(size), "-h", str(size)], check=True, capture_output=True)
        im = Image.open(png).convert("RGBA")
    mask = Image.new("L", im.size, 0)
    ImageDraw.Draw(mask).rounded_rectangle((0, 0, size - 1, size - 1), round(size * 0.21), fill=255)
    im.putalpha(mask)
    return im


def draw(meta: dict, mark: Image.Image) -> Image.Image:
    img = Image.new("RGBA", (W, H), BG + (255,))
    glow = Image.new("RGBA", (W, H), (0, 0, 0, 0))
    ImageDraw.Draw(glow).ellipse((720, -260, 1420, 360), fill=ACCENT + (60,))
    img.alpha_composite(glow.filter(ImageFilter.GaussianBlur(120)))
    d = ImageDraw.Draw(img)

    # masthead: logo, "IgnisYeet R&D", the report number and kind on the right
    img.alpha_composite(mark, (X0, 56))
    d.text((X0 + mark.width + 18, 56 + mark.height / 2), "IgnisYeet", font=ImageFont.truetype(LATIN_BOLD, 34), fill=INK, anchor="lm")
    wm = ImageFont.truetype(LATIN_BOLD, 34).getlength("IgnisYeet")
    d.text((X0 + mark.width + 18 + wm + 14, 56 + mark.height / 2), "R&D", font=ImageFont.truetype(LATIN_MEDIUM, 34), fill=INK3, anchor="lm")
    tag = f"{meta['id']}  ·  {meta['kind']['en']}"
    d.text((X1, 56 + mark.height / 2), tag, font=ImageFont.truetype(MONO, 24), fill=INK2, anchor="rm")

    # titles: Japanese (large), English (below); the block sits between the masthead and the footer
    ja_font, ja = fit(meta["title"]["ja"], JP_BOLD, range(56, 45, -2), X1 - X0, 3)
    en_font, en = fit(meta["title"]["en"], LATIN_MEDIUM, range(32, 27, -1), X1 - X0, 3)
    ja_lh, en_lh = round(ja_font.size * 1.32), round(en_font.size * 1.34)
    block = len(ja) * ja_lh + 26 + len(en) * en_lh
    top, bottom = 56 + mark.height + 40, H - 120
    y = top + max(0, (bottom - top - block) // 2)
    for line in ja:
        d.text((X0, y), line, font=ja_font, fill=INK)
        y += ja_lh
    y += 26
    for line in en:
        d.text((X0, y), line, font=en_font, fill=INK2)
        y += en_lh

    # footer: accent bar, authors and date
    d.rectangle((X0, H - 96, X0 + 120, H - 90), fill=ACCENT)
    d.text((X0, H - 56), f"{meta['authors']['en']}  ·  {meta['date']['en']}", font=ImageFont.truetype(LATIN_REGULAR, 26), fill=INK2, anchor="ls")
    return img


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--report", help="one report id (default: every report)")
    args = ap.parse_args()
    metas = sorted(CONTENT.glob("*/meta.json"))
    if args.report:
        metas = [m for m in metas if m.parent.name == args.report]
        if not metas:
            raise SystemExit(f"no report {args.report}")
    mark = logo_mark(72)
    for m in metas:
        meta = json.loads(m.read_text())
        out = PUBLIC / meta["id"] / "ogp.png"
        draw(meta, mark).convert("RGB").save(out, optimize=True)
        print(f"wrote {out.relative_to(WEB.parent)}")


if __name__ == "__main__":
    main()
