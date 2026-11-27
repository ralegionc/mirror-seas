"""Rebuild everything from the downloaded tables. Order matters.
Downloads (FishBase/SeaLifeBase parquet, O'Dea 2016 supplement) are described in DATA.md."""
import runpy
from pathlib import Path

SRC = Path(__file__).resolve().parent
for step in ["parse_odea", "resolve", "sides", "gbif_counts", "side_check", "traits", "analyze",
             "worms_sizes", "chlorophyll", "round2", "figures", "make_page"]:
    print(f"== {step}")
    runpy.run_path(str(SRC / f"{step}.py"), run_name="__main__")
