import sys
from pathlib import Path
import pandas as pd

src = Path(sys.argv[1])
target = Path(sys.argv[2])
target.parent.mkdir(parents=True, exist_ok=True)
f = pd.read_parquet(src, columns=["genome_id"])
ids = set(f["genome_id"].dropna().astype(str))
if not ids or "" in ids:
    raise ValueError("Empty reference ID dictionary")
target.write_text("".join(x + "\n" for x in sorted(ids)))
print("Reference genome IDs", len(ids))
