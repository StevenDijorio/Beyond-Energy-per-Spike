"""Refresh the manuscript preview from the typeset PDF. Requires pypdfium2 and Pillow."""
from pathlib import Path
from PIL import Image
from pypdfium2 import PdfDocument

site = Path(__file__).resolve().parent
pages = site / "pages"
pages.mkdir(exist_ok=True)
with PdfDocument(site.parent / "paper" / "Beyond-Energy-per-Spike.pdf") as document:
    for number, page in enumerate(document, start=1):
        image = page.render(scale=2.25).to_pil().convert("RGB")
        image = image.quantize(colors=128, dither=Image.Dither.NONE)
        image.save(pages / f"{number:02d}.png", optimize=True)
    (site / "page-count.js").write_text(f"const manuscriptPages = {len(document)};\n")
