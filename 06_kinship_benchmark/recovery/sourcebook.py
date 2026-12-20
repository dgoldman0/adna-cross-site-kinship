"""Read the pinned supplementary workbooks without running macros or exporting them."""
from io import BytesIO
from xml.etree import ElementTree as et
from zipfile import ZipFile


def rows(folder, book, sheet, skip=0):
    if book == "S":
        src = folder / "41586_2024_7651_MOESM4_ESM.xlsx"
    else:
        with ZipFile(folder / "41586_2024_8418_MOESM3_ESM.zip") as outer:
            name, = [s for s in outer.namelist() if s.startswith(f"TableS{book}_")]
            src = BytesIO(outer.read(name))
    with ZipFile(src) as z:
        strings = []
        if "xl/sharedStrings.xml" in z.namelist():
            strings = ["".join(t.text or "" for t in s.findall(".//{*}t"))
                       for s in et.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open(f"xl/worksheets/sheet{sheet}.xml") as h:
            for _, row in et.iterparse(h):
                if not row.tag.endswith("}row"):
                    continue
                num = int(row.get("r"))
                rec = {}
                for cell in row.findall("{*}c"):
                    v = cell.findtext("{*}v")
                    if cell.get("t") == "inlineStr":
                        v = "".join(t.text or "" for t in cell.findall(".//{*}t"))
                    if v:
                        key = cell.get("r").rstrip("0123456789")
                        rec[key] = (strings[int(v)] if cell.get("t") == "s" else v).strip()
                row.clear()
                if rec and num > skip:
                    yield num, rec
