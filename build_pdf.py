#!/usr/bin/env python3
"""Compile the academic Markdown preprint into a typeset publication-grade PDF via Chrome Headless.

Imports battle-tested academic print styles from preprint_pdf_css.py and adds:
  - Scoped compact typography (8.1pt) exclusively for Section 6 References (<ol class="references">),
    preserving full 9.8pt body text for numbered lists in the manuscript body
  - Colspan sub-banner promotion with non-orphaning <tbody> grouping for multi-panel tables
  - Targeted white-space: nowrap wrapping (text-node safe) for CIs, scientific exponents,
    ISO dates (YYYY-MM-DD), receptor tokens (IL-4Rα, IL-5Rα), and bracketed counts ([n1 vs n2])
  - Non-hyphenated code styling and orphan/widow paragraph control
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import markdown

from preprint_pdf_css import ACADEMIC_PRINT_CSS

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.md"
PDF_PATH = ROOT / "Anti_T2_Biologics_COPD_Cardiovascular_Pharmacovigilance_Preprint.pdf"

EXTRA_PRINT_CSS = """
code, pre, .identifier {
  hyphens: none;
  -webkit-hyphens: none;
}
code {
  font-size: 0.86em;
  padding: 0 1pt;
  background: #f3f4f6;
  border-radius: 2pt;
}
.nowrap, span.ci-nowrap, span.sci-nowrap {
  white-space: nowrap;
}
body {
  max-width: 100%;
  margin: 0;
  padding: 0;
}
p {
  orphans: 3;
  widows: 3;
}
ul, ol {
  font-size: 9.8pt;
  line-height: 1.46;
  margin: 5pt 0 8pt 0;
  padding-left: 18pt;
}
ul li, ol li {
  margin-bottom: 3pt;
  orphans: 2;
  widows: 2;
}
h1 {
  font-size: 14.8pt;
  line-height: 1.25;
  margin-top: 0;
  margin-bottom: 8pt;
  border-bottom: 1.5pt solid #1e3a8a;
  padding-bottom: 6pt;
}
h2 {
  font-size: 11.6pt;
  margin-top: 14pt;
  margin-bottom: 5pt;
  color: #1e3a8a;
  border-bottom: 0.6pt solid #cbd5e1;
  padding-bottom: 2pt;
  break-after: avoid;
  page-break-after: avoid;
}
h3 {
  font-size: 10.2pt;
  margin-top: 10pt;
  margin-bottom: 4pt;
  break-after: avoid;
  page-break-after: avoid;
}
h4 {
  font-size: 9.1pt;
  margin-top: 10pt;
  margin-bottom: 4pt;
  color: #1f2937;
  break-after: avoid;
  page-break-after: avoid;
}
blockquote {
  border-left: 3pt solid #1e3a8a;
  background: #f8fafc;
  margin: 8pt 0 10pt 0;
  padding: 6pt 10pt;
  font-size: 8.6pt;
  color: #334155;
}
table {
  font-size: 6.7pt;
  line-height: 1.28;
  margin: 6pt 0 10pt 0;
  table-layout: auto;
}
th, td {
  padding: 2.6pt 3.2pt;
}
tr.subbanner-row, td.subbanner {
  break-after: avoid;
  page-break-after: avoid;
}
tbody.keep-subbanner {
  break-inside: avoid;
  page-break-inside: avoid;
}
td.subbanner {
  background: #eff6ff;
  color: #1e3a8a;
  font-weight: 700;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  padding: 3.8pt 5pt;
  border-top: 1.1pt solid #93c5fd;
  text-align: left !important;
}
figure, p:has(img) {
  break-inside: avoid;
  page-break-inside: avoid;
  margin: 8pt 0 4pt 0;
}
img {
  max-height: 5.3in;
  width: auto;
  max-width: 100%;
  border: 0.5pt solid #e5e7eb;
  padding: 2pt;
  background: #ffffff;
}
ol.references {
  font-size: 8.1pt;
  line-height: 1.35;
  padding-left: 18pt;
}
ol.references li {
  margin-bottom: 2.5pt;
}
a {
  color: #1d4ed8;
  text-decoration: none;
}
"""


def find_chrome() -> str:
    """Locate Chrome/Chromium headless binary portably across macOS and Linux."""
    candidates = [
        os.environ.get("CHROME_BIN", ""),
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome") or "",
        shutil.which("chromium") or "",
        shutil.which("chromium-browser") or "",
    ]
    for cand in candidates:
        if cand and Path(cand).exists():
            return cand
    raise RuntimeError("Could not locate Google Chrome or Chromium headless binary.")


def tag_references_ol(html: str) -> str:
    """Apply class='references' strictly to the <ol> under Section 6 References."""
    return re.sub(
        r"(<h2[^>]*>[^<]*References[^<]*</h2>\s*)<ol>",
        r'\1<ol class="references">',
        html,
        count=1,
        flags=re.IGNORECASE,
    )


def promote_table_subbanners(html: str) -> str:
    """Convert section sub-banner rows (first cell bold heading, remaining cells empty) into
    full-width colspan sub-banner cells grouped with their following data row to prevent orphaning.
    """
    table_pat = re.compile(r"(<table>.*?</table>)", flags=re.DOTALL)

    def process_table(match: re.Match[str]) -> str:
        tbl = match.group(1)
        thead_m = re.search(r"<thead>(.*?)</thead>", tbl, flags=re.DOTALL)
        if not thead_m:
            return tbl
        n_cols = len(re.findall(r"<th\b", thead_m.group(1)))
        if n_cols < 2:
            return tbl

        tbody_m = re.search(r"<tbody>(.*?)</tbody>", tbl, flags=re.DOTALL)
        if not tbody_m:
            return tbl

        row_list = re.findall(r"<tr>.*?</tr>", tbody_m.group(1), flags=re.DOTALL)
        if not row_list:
            return tbl

        # Detect sub-banner rows: cell 0 has <strong>...</strong> and all remaining cells are empty
        is_banner: list[bool] = []
        banner_html: list[str] = []
        for r in row_list:
            cells = re.findall(r"<td[^>]*>(.*?)</td>", r, flags=re.DOTALL)
            if (
                len(cells) == n_cols
                and "<strong>" in cells[0]
                and all(c.strip() == "" for c in cells[1:])
            ):
                is_banner.append(True)
                banner_html.append(
                    f'<tr class="subbanner-row"><td colspan="{n_cols}" class="subbanner">{cells[0].strip()}</td></tr>'
                )
            else:
                is_banner.append(False)
                banner_html.append(r)

        if not any(is_banner):
            return tbl

        # Build grouped <tbody> segments: each sub-banner + its immediate next data row share a
        # <tbody class="keep-subbanner"> block so Chrome Print never orphans a sub-banner at page bottom.
        new_bodies: list[str] = []
        buf: list[str] = []
        i = 0
        while i < len(row_list):
            if is_banner[i]:
                if buf:
                    new_bodies.append("<tbody>\n" + "\n".join(buf) + "\n</tbody>")
                    buf = []
                if i + 1 < len(row_list) and not is_banner[i + 1]:
                    new_bodies.append(
                        '<tbody class="keep-subbanner">\n'
                        + banner_html[i]
                        + "\n"
                        + banner_html[i + 1]
                        + "\n</tbody>"
                    )
                    i += 2
                else:
                    new_bodies.append('<tbody class="keep-subbanner">\n' + banner_html[i] + "\n</tbody>")
                    i += 1
            else:
                buf.append(banner_html[i])
                i += 1
        if buf:
            new_bodies.append("<tbody>\n" + "\n".join(buf) + "\n</tbody>")

        return tbl[: tbody_m.start()] + "\n".join(new_bodies) + tbl[tbody_m.end() :]

    return table_pat.sub(process_table, html)


def wrap_nonbreaking_tokens(html: str) -> str:
    """Prevent awkward mid-token breaks for scientific exponents, CIs, ISO dates, receptor names, and bracketed counts."""
    # First wrap scientific notation spanning <sup> tags (e.g. 7.32 × 10<sup>−10</sup>)
    html = re.sub(
        r"(\d+(?:\.\d+)?\s*(?:&times;|×)\s*10<sup>[−\-]?\d+</sup>)",
        r'<span class="sci-nowrap">\1</span>',
        html,
    )

    # Now operate strictly on text segments outside HTML tags and outside <code>/<a>/<style>/<title>
    parts = re.split(r"(<[^>]+>)", html)
    skip_depth = 0
    skip_tags = {"code", "pre", "a", "style", "title"}

    out: list[str] = []
    for part in parts:
        if part.startswith("<"):
            tag_m = re.match(r"</?([a-zA-Z0-9]+)", part)
            if tag_m:
                tname = tag_m.group(1).lower()
                if tname in skip_tags:
                    if part.startswith("</"):
                        skip_depth = max(skip_depth - 1, 0)
                    elif not part.endswith("/>"):
                        skip_depth += 1
            out.append(part)
            continue

        if skip_depth > 0:
            out.append(part)
            continue

        txt = part
        # Parenthesized numeric CIs (e.g. (0.78–1.49))
        txt = re.sub(
            r"(\([−\-]?\d+(?:\.\d+)?[–\-][−\-]?\d+(?:\.\d+)?\))",
            r'<span class="ci-nowrap">\1</span>',
            txt,
        )
        # ISO dates YYYY-MM-DD
        txt = re.sub(
            r"(\b\d{4}-\d{2}-\d{2}\b)",
            r'<span class="nowrap">\1</span>',
            txt,
        )
        # Receptor tokens (IL-4Rα, IL-5Rα, IL-5/5Rα, IL-5/IL-5Rα)
        txt = re.sub(
            r"(IL-(?:4Rα|5Rα|5/5Rα|5/IL-5Rα))",
            r'<span class="nowrap">\1</span>',
            txt,
        )
        # Bracketed counts (e.g. [63], [63 vs 6], [39–105], [1,525])
        txt = re.sub(
            r"(\[\d[\d,]*(?:\s*(?:vs|[–\-])\s*\d[\d,]*)?\])",
            r'<span class="nowrap">\1</span>',
            txt,
        )
        out.append(txt)

    return "".join(out)


def build_pdf() -> None:
    if not MD_PATH.exists():
        raise FileNotFoundError(f"Missing preprint markdown: {MD_PATH}")

    md_text = MD_PATH.read_text(encoding="utf-8")
    body_html = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"],
    )
    body_html = tag_references_ol(body_html)
    body_html = promote_table_subbanners(body_html)
    body_html = wrap_nonbreaking_tokens(body_html)

    # Resolve relative figure image paths to file:// URIs for Chrome headless
    def fix_img_src(match: re.Match[str]) -> str:
        src = match.group(1)
        if src.startswith(("http://", "https://", "file://", "data:")):
            return match.group(0)
        abs_img = (ROOT / src).resolve()
        return f'src="{abs_img.as_uri()}"'

    body_html = re.sub(r'src="([^"]+)"', fix_img_src, body_html)

    full_html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>Cardiovascular Safety, Eosinophilic Rebound, and Co-Medication Forensics of Anti-T2 Biologics in COPD</title>
<style>
{ACADEMIC_PRINT_CSS}
{EXTRA_PRINT_CSS}
</style>
</head>
<body>
{body_html}
</body>
</html>
"""

    chrome = find_chrome()
    with tempfile.NamedTemporaryFile("w", suffix=".html", delete=False, encoding="utf-8") as tf:
        tf.write(full_html)
        tmp_html = Path(tf.name)

    try:
        cmd = [
            chrome,
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--allow-file-access-from-files",
            "--no-pdf-header-footer",
            f"--print-to-pdf={PDF_PATH}",
            tmp_html.as_uri(),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if res.returncode != 0 or not PDF_PATH.exists():
            raise RuntimeError(f"Chrome PDF build failed (rc={res.returncode}): {res.stderr[:400]}")
    finally:
        tmp_html.unlink(missing_ok=True)

    size_kb = PDF_PATH.stat().st_size / 1024.0
    print(f"[PDF] Built {PDF_PATH.name} ({size_kb:.1f} KB)")


if __name__ == "__main__":
    build_pdf()
