"""Rebuild the GSW zero panel from the staged Board file."""

import csv
import gzip
import hashlib
import io
from pathlib import Path

source = Path("/tmp/sota-data/feds200628.csv.gz")
dest = Path("data/gsw.csv.gz")
with gzip.open(source, "rt") as f:
    for _ in range(9):
        next(f)
    reader = csv.DictReader(f)
    rows = list(reader)
fields = ["Date"] + [f"SVENY{i:02}" for i in range(1, 31)]
out = io.StringIO()
writer = csv.DictWriter(out, fields, extrasaction="ignore", lineterminator="\n")
writer.writeheader()
writer.writerows(rows)
raw = out.getvalue().encode()
dest.write_bytes(gzip.compress(raw, mtime=0))
print(len(rows), len(reader.fieldnames), len(fields))
for blob in (source.read_bytes(), raw, dest.read_bytes()):
    print(len(blob), hashlib.sha256(blob).hexdigest())
