"""Module 8: build the mini-paper report (HTML with embedded figures) + Word + Markdown, and audit the figures.

python build_report.py --md report.md --out OUTDIR [--stem report] [--no-docx]

report.md is ordinary Markdown (tables, lists, headings) plus figure blocks:

    ::: figure Figure 2 | figs/fig2_groups.png
    **Figure 2. Title as one claim.** (A) ... (B) ... Legend text, n per group, statistics, thresholds.
    :::

Start from assets/report_template.md. The script:
  1. renders HTML (pandoc if available, else python-markdown), embeds each image as base64 with alt = label,
     puts the legend directly under its figure, applies a clean paper stylesheet;
  2. exports .docx (Arial 10, bordered tables, images 16 cm) and .md (+ extracted figure files) with pandoc;
  3. audits: labels sequential (Figure 1..n, Figure S1..n), every figure cited in the text, every image file exists,
     no two slots share an identical image (md5), legend starts with the label; writes figure_manifest.tsv
     (label, source file, md5, legend first sentence) - read it once by eye: a legend describing panels the image
     does not have is the error this catches best.
Exit code 1 if the audit finds an error (the report is still written so you can look at it).
"""
import argparse, base64, csv, hashlib, html, os, re, shutil, subprocess, sys
from collections import Counter

ap = argparse.ArgumentParser(); ap.add_argument("--md", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--stem", default="report"); ap.add_argument("--no-docx", action="store_true")
a = ap.parse_args(); a.out = os.path.abspath(a.out); os.makedirs(a.out, exist_ok=True); base = os.path.dirname(os.path.abspath(a.md))
src = open(a.md, encoding="utf-8").read()
CSS = """body{font-family:Arial,Helvetica,sans-serif;max-width:1000px;margin:24px auto;padding:0 18px;color:#222;line-height:1.55;font-size:15px}
h1{font-size:24px;line-height:1.3}h2{font-size:19px;margin-top:34px;border-bottom:1px solid #ddd;padding-bottom:4px}h3{font-size:16px;margin-top:22px}
.meta{color:#666;font-size:13px}.fig{margin:22px 0 8px}.fig img{width:100%;border:1px solid #eee}.legend{font-size:13px;color:#333;margin:6px 0 22px}
table{border-collapse:collapse;font-size:12.5px;margin:10px 0 18px}th,td{border-bottom:1px solid #e3e3e3;padding:3px 8px;text-align:left;vertical-align:top}
th{background:#f6f6f6}.box{border:1px solid #2E6DA4;background:#F3F7FB;padding:10px 16px;margin:18px 0}code{font-size:12.5px;background:#f4f4f4;padding:0 3px}"""

def md2html(t):
    if shutil.which("pandoc"):
        return subprocess.run(["pandoc", "-f", "markdown+pipe_tables", "-t", "html"], input=t, capture_output=True, text=True, check=True).stdout
    import markdown
    return markdown.markdown(t, extensions=["tables"])

pat = re.compile(r"^::: *figure +(.+?) *\| *(.+?) *\n(.*?)\n:::\s*$", re.S | re.M)
parts, figs, pos = [], [], 0
for m in pat.finditer(src):
    parts.append(("md", src[pos:m.start()])); label, path, legend = m.group(1).strip(), m.group(2).strip(), m.group(3).strip()
    figs.append(dict(label=label, path=path, legend=legend)); parts.append(("fig", len(figs) - 1)); pos = m.end()
parts.append(("md", src[pos:]))

errors, warns, body = [], [], []
for kind, x in parts:
    if kind == "md":
        body.append(md2html(x)); continue
    f = figs[x]; p = f["path"] if os.path.isabs(f["path"]) else os.path.join(base, f["path"])
    if not os.path.exists(p):
        errors.append(f"{f['label']}: image not found: {f['path']}"); f["md5"] = ""; body.append(f"<p><b>[missing image {html.escape(f['path'])}]</b></p>")
    else:
        raw = open(p, "rb").read(); f["md5"] = hashlib.md5(raw).hexdigest(); ext = os.path.splitext(p)[1].lstrip(".").lower().replace("jpg", "jpeg")
        body.append(f'<div class="fig"><img src="data:image/{ext};base64,{base64.b64encode(raw).decode()}" alt="{html.escape(f["label"])}"></div>')
    leg = md2html(f["legend"]).strip(); leg = re.sub(r"^<p>", '<p class="legend">', leg) if leg.startswith("<p>") else f'<p class="legend">{leg}</p>'
    body.append(leg)

# ---- audit ----
def seq(prefix):
    ns = [int(re.match(prefix + r"(\d+)$", f["label"]).group(1)) for f in figs if re.match(prefix + r"\d+$", f["label"])]
    if ns and ns != list(range(1, len(ns) + 1)): errors.append(f"{prefix.strip()} numbering not sequential: {ns}")
seq("Figure "); seq("Figure S")
text_only = pat.sub("", src)
for f in figs:
    if not re.search(re.escape(f["label"]) + r"(?![0-9])", text_only) and not re.search(re.escape(f["label"]).replace("Figure", "Figures?") + r"[^.]*", text_only):
        warns.append(f"{f['label']} is never cited in the text")
    first = re.sub(r"[*_]", "", f["legend"]).strip()
    if not first.startswith(f["label"]): warns.append(f"{f['label']}: legend does not start with its label")
dup = Counter(f["md5"] for f in figs if f.get("md5"))
for h_ in [k for k, n in dup.items() if n > 1]: errors.append("identical image used in several slots: " + ", ".join(f["label"] for f in figs if f.get("md5") == h_))
for f in figs:
    b = os.path.basename(f["path"]); same = [g["label"] for g in figs if os.path.basename(g["path"]) == b and g["path"] != f["path"]]
    if same: warns.append(f"{f['label']}: another figure uses a different file with the same name ({b}) - check you inserted the right one")
def first_two(t):
    t = re.sub(r"[*_]", "", t).strip(); return " ".join(re.split(r"(?<=\.)\s+", t)[:2])
with open(f"{a.out}/figure_manifest.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t"); w.writerow(["label", "source", "md5", "legend_start"])
    for f in figs: w.writerow([f["label"], f["path"], f.get("md5", ""), first_two(f["legend"])])

title = re.search(r"^# (.+)$", src, re.M); title = title.group(1) if title else a.stem
H = f"<!doctype html><html><head><meta charset='utf-8'><title>{html.escape(title)}</title><style>{CSS}</style></head><body>{''.join(body)}</body></html>"
hp = f"{a.out}/{a.stem}.html"; open(hp, "w", encoding="utf-8").write(H)

# ---- exports ----
if not a.no_docx and shutil.which("pandoc"):
    from bs4 import BeautifulSoup
    figdir = f"{a.out}/{a.stem}_figures"; os.makedirs(figdir, exist_ok=True); soup = BeautifulSoup(H, "html.parser")
    for s in soup.find_all("style"): s.decompose()
    for img in soup.find_all("img"):
        m = re.match(r"data:image/(\w+);base64,(.*)", img.get("src", ""), re.S)
        if m:
            fn = f"{figdir}/{re.sub(r'[^A-Za-z0-9]+', '_', img.get('alt', 'fig')).strip('_')}.png"; open(fn, "wb").write(base64.b64decode(m.group(2))); img["src"] = os.path.relpath(fn, a.out)
    tmp = f"{a.out}/.{a.stem}_export.html"; open(tmp, "w", encoding="utf-8").write(str(soup))
    subprocess.run(["pandoc", tmp, "-f", "html", "-t", "gfm-raw_html+pipe_tables", "--wrap=none", "-o", f"{a.out}/{a.stem}.md"], check=True, cwd=a.out)
    for img in soup.find_all("img"): img["width"] = "16cm"
    open(tmp, "w", encoding="utf-8").write(str(soup))
    subprocess.run(["pandoc", tmp, "-f", "html", "-t", "docx", "-o", f"{a.out}/{a.stem}.docx", "--resource-path", a.out], check=True, cwd=a.out); os.remove(tmp)
    try:
        from docx import Document; from docx.shared import Pt; from docx.oxml import OxmlElement; from docx.oxml.ns import qn
        d = Document(f"{a.out}/{a.stem}.docx")
        for st in ["Normal", "Body Text", "First Paragraph", "Compact"]:
            if st in [s.name for s in d.styles]: d.styles[st].font.name = "Arial"; d.styles[st].font.size = Pt(10)
        for t in d.tables:
            b = OxmlElement("w:tblBorders")
            for e in ["top", "left", "bottom", "right", "insideH", "insideV"]:
                el = OxmlElement(f"w:{e}"); el.set(qn("w:val"), "single"); el.set(qn("w:sz"), "4"); el.set(qn("w:color"), "999999"); b.append(el)
            t._tbl.tblPr.append(b)
        d.save(f"{a.out}/{a.stem}.docx")
    except ImportError:
        warns.append("python-docx not installed: docx not restyled")
elif not a.no_docx:
    warns.append("pandoc not found: only HTML written")

print(f"figures: {len(figs)} | errors: {len(errors)} | warnings: {len(warns)}")
for e in errors: print("ERROR  ", e)
for w in warns: print("warning", w)
print("wrote", hp, "and figure_manifest.tsv")
sys.exit(1 if errors else 0)
