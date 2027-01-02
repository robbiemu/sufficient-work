"""Rebuild the private field-comparison draft with cached TeX resources."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
from xml.sax.saxutils import escape

from pypdf import PdfReader

base = Path(__file__).resolve().parent
os.chdir(base)
temp = base / "tmp" / "pdfs"
temp.mkdir(parents=True, exist_ok=True)
output = base / "output" / "pdf"
output.mkdir(parents=True, exist_ok=True)
pdf = temp / "field-covers.pdf"
subprocess.run(["tectonic", "--only-cached", "--keep-logs", "--outdir", str(temp),
                "field-covers.tex"], check=True)
log = pdf.with_suffix(".log").read_text()
if any(s in log for s in ("Overfull", "Underfull", "Missing character", "LaTeX Warning",
                          "undefined references", "Package hyperref Warning")):
    raise RuntimeError("Check TeX diagnostics in tmp/pdfs/field-covers.log")
reader = PdfReader(pdf)
if (len(reader.pages) != 9 or len(reader.outline) != 10 or
        reader.metadata.title != "Circuit covers of representable matroids in different characteristics"):
    raise ValueError("Unexpected length, bookmarks or title")
if [(d.title, reader.get_destination_page_number(d)) for d in reader.outline[-2:]] != [
        ("Open problems", 7), ("Scope, verification and references", 8)]:
    raise ValueError("Check the open problems and references bookmarks")
requested, urls = set(), set()
for page in reader.pages:
    for ref in page.get("/Annots", []):
        action = ref.get_object().get("/A", {})
        if "/D" in action:
            requested.add(str(action["/D"]))
        if "/URI" in action:
            urls.add(str(action["/URI"]))
targets = {"bib" + str(i): 8 for i in range(1, 13)}
targets.update({"s3.1": 3, "s4.1": 4, "s7.1": 7})
if requested != targets.keys():
    raise ValueError("Check the bibliography and section link inventory")
for name, index in targets.items():
    if reader.get_destination_page_number(reader.named_destinations[name]) != index:
        raise ValueError(f"Incorrect destination for {name}")
if (len(urls) != 20 or "https://doi.org/10.5281/zenodo.25009393" not in urls
        or not all(url.startswith("https://") for url in urls)):
    raise ValueError("Check external link inventory")
(temp / "links.txt").write_text("\n".join(sorted(urls)) + "\n")
env = os.environ.copy()
if sys.platform == "darwin" and "FONTCONFIG_FILE" not in env:
    (temp / "fontcache").mkdir(exist_ok=True)
    config = temp / "fonts.conf"
    config.write_text('<?xml version="1.0"?><fontconfig><dir>/System/Library/Fonts/Supplemental</dir>'
                      '<cachedir>' + escape(str(temp / "fontcache")) + '</cachedir></fontconfig>\n')
    env["FONTCONFIG_FILE"] = str(config)
subprocess.run(["pdftoppm", "-scale-to", "950", "-png", str(pdf), str(temp / "page")],
               env=env, check=True)
dest = output / "circuit-covers-of-representable-matroids-in-different-characteristics.pdf"
shutil.copyfile(pdf, dest)
print("Verified 9 pages, 10 bookmarks, 3 section targets, 12 bibliography targets and 20 distinct HTTPS links.")
