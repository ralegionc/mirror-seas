"""Parse O'Dea et al. 2016 (Sci. Adv.) table S4: mitochondrial K2P distances between
sister clades on either side of the Isthmus of Panama. This is the most recent
compilation of DNA-confirmed transisthmian sister pairs (it extends Lessios 2008).

The PDF table has multi-line taxon cells that are vertically centred on the numeric
row, so rows are rebuilt from word coordinates: every numeric 'mean divergence' cell is
an anchor and each taxon text line is given to the nearest anchor (or to a section
header if it is one).

Output: data/derived/odea_table_s4.csv
"""
import re
from pathlib import Path

import fitz
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
PDF = ROOT / "data/lit/supp_PMC4988774/1600883_SM.pdf"
OUT = ROOT / "data/derived/odea_table_s4.csv"

GROUPS = {"Fishes", "Gastropods", "Bivalves", "Echinoids", "Crustaceans", "Echinoderms",
          "Asteroids", "Ophiuroids", "Holothurians", "Cnidarians", "Sponges", "Polychaetes",
          "Bryozoans", "Brachiopods", "Cephalopods", "Sipunculans", "Ascidians", "Tunicates",
          "Mammals", "Reptiles", "Birds", "Algae", "Plants", "Isopods", "Amphipods",
          "Decapods", "Barnacles", "Copepods", "Chitons", "Scaphopods", "Annelids",
          "Molluscs", "Echinoderms"}
NUM = re.compile(r"^-?\d+(\.\d+)?$")


def page_rows(page):
    words = page.get_text("words")  # x0,y0,x1,y1,word,block,line,wno
    W = page.rect.width
    # column x-boundaries from the header (in points); taxon column ends ~ 95 pt
    tax = [w for w in words if w[0] < 0.115 * W]
    nums = [w for w in words if 0.115 * W <= w[0] < 0.165 * W and NUM.match(w[4])]
    ages = [w for w in words if 0.205 * W <= w[0] < 0.26 * W and NUM.match(w[4])]
    rate = [w for w in words if 0.165 * W <= w[0] < 0.205 * W and NUM.match(w[4])]
    refs = [w for w in words if w[0] > 0.88 * W]
    return words, tax, nums, ages, rate, refs


def lines_of(ws, tol=2.0):
    ws = sorted(ws, key=lambda w: (round(w[1]), w[0]))
    out = []
    for w in ws:
        if out and abs(out[-1][0] - w[1]) < tol:
            out[-1][1].append(w)
        else:
            out.append([w[1], [w]])
    return [(y, " ".join(x[4] for x in sorted(ws_, key=lambda w: w[0])),
             (y + max(x[3] for x in ws_)) / 2) for y, ws_ in out]


def near(y, cells, tol=4):
    c = [w for w in cells if abs((w[1] + w[3]) / 2 - y) < tol]
    return c[0][4] if c else None


def main():
    doc = fitz.open(PDF)
    recs = []
    group, calib = None, None
    started = False
    for pn in range(doc.page_count):
        txt = doc[pn].get_text()
        if "Taxon / clade" in txt and "ATP8" in txt:
            started = True
        if not started:
            continue
        words, tax, nums, ages, rate, refs = page_rows(doc[pn])
        anchors = [((w[1] + w[3]) / 2, w[4]) for w in nums]
        tlines = lines_of(tax)
        reflines = lines_of(refs)
        # gather events in y order: headers and taxon lines
        bucket = {i: [] for i in range(len(anchors))}
        events = []
        for y0, text, ym in tlines:
            t = text.strip()
            if t in GROUPS:
                events.append((ym, "group", t))
                continue
            if t.startswith("Calibration") or t.startswith("No fossil") or t.startswith("No calibration") \
                    or t in ("from fossils", "fromfossils", "calibration"):
                events.append((ym, "calib", t))
                continue
            if t in ("Median", "Minimum", "Maximum", "Mean"):
                events.append((ym, "summary", t))
                continue
            if not anchors:
                continue
            i = min(range(len(anchors)), key=lambda k: abs(anchors[k][0] - ym))
            bucket[i].append((ym, t))
        for i, (ya, val) in enumerate(anchors):
            events.append((ya, "row", i))
        events.sort(key=lambda e: e[0])
        summary_y = [e[0] for e in events if e[1] == "summary"]
        for ym, kind, v in events:
            if kind == "group":
                group = v
            elif kind == "calib":
                calib = v if not v.startswith("from") else calib
            elif kind == "row":
                ya, val = anchors[v]
                if any(abs(ya - s) < 4 for s in summary_y):
                    continue
                name = " ".join(t for _, t in sorted(bucket[v]))
                ref = " ".join(t for y, t, ym2 in reflines if abs(ym2 - ya) < 14)
                recs.append(dict(page=pn, group=group, calibration=calib, taxa=name,
                                 mean_div=float(val), rate=near(ya, rate), age_ma=near(ya, ages),
                                 ref=ref))
    df = pd.DataFrame(recs)
    df["taxa"] = df["taxa"].str.replace(r"\s+", " ", regex=True).str.strip()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT, index=False)
    print(len(df), "rows")
    print(df.groupby("group").size())


if __name__ == "__main__":
    main()
