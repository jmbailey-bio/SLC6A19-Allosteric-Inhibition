#!/usr/bin/env python3
"""Compile SLC6A19_Allosteric_Inhibition_Preprint.md to Publication-Grade PDF via Headless Chrome.

Portable script (zero hardcoded local user paths) that:
  1. Converts SLC6A19_Allosteric_Inhibition_Preprint.md to styled academic HTML.
  2. Injects zero-width <wbr> break points inside SMILES code cells in Table 5 for clean
     column wrapping without altering extracted text characters.
  3. Renders SLC6A19_Allosteric_Inhibition_Preprint.pdf via headless Chrome/Chromium.
  4. Renders every PDF page to .cache/pdf_pages/page_XX.png via PyMuPDF and reports exact
     page count, minimum font size across all pages, and replacement-glyph (U+FFFD) check.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pymupdf
import markdown

ROOT = Path(__file__).resolve().parent
MD_PATH = ROOT / "SLC6A19_Allosteric_Inhibition_Preprint.md"
PDF_PATH = ROOT / "SLC6A19_Allosteric_Inhibition_Preprint.pdf"
CACHE_PDF = ROOT / ".cache" / "pdf_pages"
HTML_CACHE = ROOT / ".cache" / "preprint_render.html"

CSS = """
@page {
  size: letter;
  margin: 0.66in 0.64in 0.72in 0.64in;
  @bottom-center {
    content: counter(page);
    font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
    font-size: 8.2pt;
    color: #475569;
  }
}
@page :first {
  @bottom-center { content: none; }
}
body {
  font-family: Georgia, "Times New Roman", serif;
  font-size: 9.6pt;
  line-height: 1.44;
  color: #111827;
  margin: 0;
  padding: 0;
}
h1 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 15.2pt;
  line-height: 1.24;
  color: #0f172a;
  margin: 0 0 8px 0;
  padding-bottom: 6px;
  border-bottom: 2px solid #0f766e;
  page-break-after: avoid;
}
h2 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 11.4pt;
  color: #0f172a;
  margin: 15px 0 6px 0;
  padding-bottom: 2px;
  border-bottom: 1px solid #cbd5e1;
  page-break-after: avoid;
}
h3 {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 10.0pt;
  color: #1e293b;
  margin: 11px 0 4px 0;
  page-break-after: avoid;
}
p {
  margin: 0 0 7px 0;
  text-align: justify;
  hyphens: auto;
  -webkit-hyphens: auto;
}
ul, ol {
  margin: 4px 0 8px 0;
  padding-left: 20px;
}
li {
  margin-bottom: 3.2px;
  text-align: justify;
  page-break-inside: avoid;
  break-inside: avoid;
}
.table-caption {
  font-size: 8.4pt;
  line-height: 1.32;
  color: #334155;
  margin: -4px 0 10px 0;
  page-break-inside: avoid;
  break-inside: avoid;
  page-break-before: avoid;
}
blockquote {
  margin: 8px 0 10px 0;
  padding: 7px 11px;
  background: #f8fafc;
  border-left: 3px solid #0f766e;
  font-size: 9.1pt;
  color: #1e293b;
}
code {
  font-family: "SFMono-Regular", Menlo, Consolas, monospace;
  font-size: 8.2pt;
  background: #f1f5f9;
  padding: 0.5px 2.5px;
  border-radius: 2px;
  hyphens: none;
  -webkit-hyphens: none;
  word-break: normal;
}
table {
  width: 100%;
  border-collapse: collapse;
  font-size: 7.6pt;
  line-height: 1.28;
  margin: 8px 0 12px 0;
  table-layout: auto;
  page-break-inside: auto;
}
table.wide-table {
  font-size: 7.2pt;
  line-height: 1.24;
}
table.smiles-table {
  font-size: 7.2pt;
  line-height: 1.24;
  table-layout: fixed;
}
table.smiles-table th:nth-child(1), table.smiles-table td:nth-child(1) { width: 8%; }
table.smiles-table th:nth-child(2), table.smiles-table td:nth-child(2) { width: 7%; }
table.smiles-table th:nth-child(3), table.smiles-table td:nth-child(3) { width: 32%; }
table.smiles-table th:nth-child(4), table.smiles-table td:nth-child(4) { width: 7%; }
table.smiles-table th:nth-child(5), table.smiles-table td:nth-child(5) { width: 7%; }
table.smiles-table th:nth-child(6), table.smiles-table td:nth-child(6) { width: 8%; }
table.smiles-table th:nth-child(7), table.smiles-table td:nth-child(7) { width: 8%; }
table.smiles-table th:nth-child(8), table.smiles-table td:nth-child(8) { width: 8%; }
table.smiles-table th:nth-child(9), table.smiles-table td:nth-child(9) { width: 8%; }
table.smiles-table th:nth-child(10), table.smiles-table td:nth-child(10) { width: 7%; }
table code {
  font-size: 7.0pt;
}
table.smiles-table code {
  font-size: 6.9pt;
  background: transparent;
  padding: 0;
  hyphens: none;
  -webkit-hyphens: none;
  overflow-wrap: break-word;
  word-break: break-word;
}
thead {
  display: table-header-group;
}
tr {
  page-break-inside: avoid;
}
th, td {
  border: 1px solid #cbd5e1;
  padding: 3.5px 4.5px;
  vertical-align: top;
  text-align: left;
  hyphens: none;
  -webkit-hyphens: none;
}
th {
  background: #f1f5f9;
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-weight: 600;
  color: #0f172a;
}
tbody tr:nth-child(even) {
  background: #fafafa;
}
.nowrap {
  white-space: nowrap;
}
figure, .figure-block {
  margin: 10px 0 12px 0;
  page-break-inside: avoid;
  text-align: center;
}
img {
  max-width: 100%;
  max-height: 4.55in;
  width: auto;
  height: auto;
  display: block;
  margin: 6px auto 5px auto;
  border: 0.5px solid #e2e8f0;
}
.fig-caption {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.1pt;
  line-height: 1.34;
  color: #334155;
  text-align: justify;
  margin: 4px 0 10px 0;
}
.meta-block {
  font-family: -apple-system, BlinkMacSystemFont, "Helvetica Neue", Arial, sans-serif;
  font-size: 8.6pt;
  line-height: 1.38;
  color: #334155;
  margin: 0 0 10px 0;
}
.refs ol {
  font-size: 8.3pt;
  line-height: 1.35;
}
"""


def find_chrome() -> str:
    env_bin = os.environ.get("CHROME_BIN")
    if env_bin and Path(env_bin).exists():
        return env_bin
    candidates = [
        "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
        "/Applications/Chromium.app/Contents/MacOS/Chromium",
        shutil.which("google-chrome"),
        shutil.which("chromium"),
        shutil.which("chromium-browser"),
    ]
    for c in candidates:
        if c and Path(c).exists():
            return c
    raise RuntimeError("Headless Chrome/Chromium binary not found; set CHROME_BIN.")


def inject_smiles_wbr(html: str) -> str:
    """Tag wide tables and add <wbr> inside SMILES <code> elements in the analogs table."""
    tables = list(re.finditer(r"<table>(.*?)</table>", html, flags=re.S))
    out_parts: list[str] = []
    last = 0
    for m in tables:
        out_parts.append(html[last : m.start()])
        inner = m.group(1)
        n_cols = len(re.findall(r"<th\b", inner.split("</tr>", 1)[0]))
        if "Canonical Isomeric SMILES" in inner:
            # Insert <wbr> after chemical punctuation inside <code>...</code> so SMILES wrap cleanly
            def wrap_code(cm: re.Match[str]) -> str:
                txt = cm.group(1)
                if len(txt) >= 18 and any(ch in txt for ch in ("(", ")", "=", "[")):
                    wrapped = re.sub(r"([)\]=])", r"\1<wbr>", txt)
                    return f"<code>{wrapped}</code>"
                return cm.group(0)

            inner_w = re.sub(r"<code>(.*?)</code>", wrap_code, inner)
            out_parts.append(f'<table class="smiles-table">{inner_w}</table>')
        elif n_cols >= 9:
            out_parts.append(f'<table class="wide-table">{inner}</table>')
        else:
            out_parts.append(m.group(0))
        last = m.end()
    out_parts.append(html[last:])
    return "".join(out_parts)


def protect_nowrap_tokens(html: str) -> str:
    """Prevent mid-exponent and mid-CI line breaks in prose and table cells."""
    # Protect scientific notation like 2.88 × 10<sup>−68</sup> or 2.88e-68
    html = re.sub(
        r"(\d+\.\d+\s*(?:&times;|×)\s*10<sup>[^<]+</sup>)",
        r'<span class="nowrap">\1</span>',
        html,
    )
    # Protect compact confidence intervals like (25.45–248.00) or [25.45–248.00]
    html = re.sub(
        r"(\(\d+\.\d+[–-]\d+\.\d+\))",
        r'<span class="nowrap">\1</span>',
        html,
    )
    return html


def convert_figures_blocks(html: str) -> str:
    """Keep each figure image paired with its caption and protect table captions from splitting."""
    pattern = re.compile(r"<p>(<img[^>]+>)</p>\s*<p>(<strong>Figure \d+.*?)</p>", flags=re.S)
    html = pattern.sub(
        r'<div class="figure-block">\1<div class="fig-caption">\2</div></div>',
        html,
    )
    html = re.sub(
        r"<p>(<em>Table \d+\..*?</em>)</p>",
        r'<p class="table-caption">\1</p>',
        html,
        flags=re.S,
    )
    # Clean typographic <= and >= in prose (HTML-escaped &lt;= and &gt;=)
    html = html.replace("&lt;= ", "≤ ").replace("&gt;= ", "≥ ")
    return html


def main() -> int:
    if not MD_PATH.exists():
        print(f"[ERROR] Missing manuscript: {MD_PATH}", file=sys.stderr)
        return 1

    md_text = MD_PATH.read_text(encoding="utf-8")
    body_html = markdown.markdown(
        md_text,
        extensions=["tables", "fenced_code", "sane_lists", "smarty"],
    )
    body_html = inject_smiles_wbr(body_html)
    body_html = protect_nowrap_tokens(body_html)
    body_html = convert_figures_blocks(body_html)

    # Resolve relative figure paths via <base href="file://..."> dynamically at render time
    base_uri = ROOT.as_uri() + "/"
    full_html = (
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n"
        f"<base href=\"{base_uri}\">\n"
        "<title>SLC6A19 Allosteric Inhibition Preprint</title>\n"
        f"<style>{CSS}</style>\n</head>\n<body>\n{body_html}\n</body>\n</html>\n"
    )
    HTML_CACHE.parent.mkdir(parents=True, exist_ok=True)
    HTML_CACHE.write_text(full_html, encoding="utf-8")

    chrome = find_chrome()
    cmd = [
        chrome,
        "--headless=new",
        "--disable-gpu",
        "--no-sandbox",
        "--allow-file-access-from-files",
        "--no-pdf-header-footer",
        f"--print-to-pdf={PDF_PATH}",
        HTML_CACHE.as_uri(),
    ]
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0 or not PDF_PATH.exists():
        print(f"[ERROR] Chrome PDF build failed:\n{res.stderr}", file=sys.stderr)
        return 1

    # Render pages to .cache/pdf_pages/ and run automated font/glyph/path-leak diagnostics
    CACHE_PDF.mkdir(parents=True, exist_ok=True)
    for old in CACHE_PDF.glob("page_*.png"):
        old.unlink()

    doc = pymupdf.open(PDF_PATH)
    min_font = 999.0
    min_font_sample = ""
    replacement_glyphs = 0
    local_path_leaks = 0
    page_text_lens: list[int] = []

    for i, page in enumerate(doc, 1):
        pix = page.get_pixmap(dpi=170)
        pix.save(CACHE_PDF / f"page_{i:02d}.png")
        txt = page.get_text("text")
        page_text_lens.append(len(txt.strip()))
        replacement_glyphs += txt.count("\ufffd")
        if re.search(r"(/Users/|/home/|C:\\Users\\|file:///)", txt):
            local_path_leaks += 1
        d = page.get_text("dict")
        for block in d.get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    st = span.get("text", "").strip()
                    sz = float(span.get("size", 999.0))
                    if st and sz < min_font:
                        min_font = sz
                        min_font_sample = f"p.{i}: '{st[:40]}' ({sz:.2f} pt)"

    # Also compute minimum non-superscript font size
    min_non_sup = 999.0
    min_non_sup_sample = ""
    for i, page in enumerate(doc, 1):
        d = page.get_text("dict")
        for block in d.get("blocks", []):
            for line in block.get("lines", []):
                for span in line.get("spans", []):
                    st = span.get("text", "").strip()
                    sz = float(span.get("size", 999.0))
                    flags = int(span.get("flags", 0))
                    is_sup = bool(flags & 1) or bool(re.fullmatch(r"[−\-]?\d{1,3}", st) and sz < 6.7)
                    if st and not is_sup and sz < min_non_sup:
                        min_non_sup = sz
                        min_non_sup_sample = f"p.{i}: '{st[:40]}' ({sz:.2f} pt)"

    print(f"[DONE] Built {PDF_PATH.name} ({PDF_PATH.stat().st_size:,} bytes, {len(doc)} pages)")
    print(f"  Rendered {len(doc)} inspection PNGs into .cache/pdf_pages/")
    print(f"  Min font size (all spans): {min_font:.2f} pt [{min_font_sample}]")
    print(f"  Min font size (non-superscript): {min_non_sup:.2f} pt [{min_non_sup_sample}]")
    print(f"  Replacement glyphs (U+FFFD): {replacement_glyphs}")
    print(f"  Local path leaks in PDF text: {local_path_leaks}")
    print(f"  Chars per page: {page_text_lens}")
    doc.close()
    if local_path_leaks > 0 or replacement_glyphs > 0:
        print("[FAIL] PDF hygiene check failed!", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
