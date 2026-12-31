"""Render or check the empirical and timing tables from the recorded run."""

import json
import sys
from pathlib import Path

result = json.loads(Path("benchmarks/results.json").read_text())
readme = Path("README.md")
text = readme.read_text()
empirical = [
    "| Date | 2Y zero % | 10Y zero % | 10Y − 2Y bp | Fit RMSE bp | 10Y par % | Duration years |",
    "|---|---:|---:|---:|---:|---:|---:|",
]
for date, row in result["empirical"].items():
    empirical.append(
        f"| {date} | {row['zero2_pct']:.4f} | {row['zero10_pct']:.4f} | {row['slope_bp']:.2f} "
        f"| {row['rmse_bp']:.4f} | {row['par10_pct']:.4f} | {row['duration10']:.4f} |"
    )
timings = [
    "| Kernel | Engine | Median ms | Time / Rust | Checksum | Absolute checksum Δ | Max absolute cell Δ |",
    "|---|---|---:|---:|---:|---:|---:|",
]
engines = {"rust": "Rust", "clang": "Clang", "numpy": "NumPy", "r": "R"}
for key, title in [("par_risk", "Par risk"), ("rich_cheap", "Rich-cheap")]:
    k = result["kernels"][key]
    for e, engine in engines.items():
        if e in k["median_ms"]:
            timings.append(
                f"| {title} | {engine} | {k['median_ms'][e]:.4f} | {k['speedup_over'][e]:.3f}× "
                f"| {k['checksums'][e]} | {k['checksum_abs_diff'][e]:.6g} | {k['max_abs_diff'][e]:.6g} |"
            )
for name, lines in [("empirical", empirical), ("timings", timings)]:
    start, end = f"<!-- {name} -->", f"<!-- /{name} -->"
    before, rest = text.split(start)
    _, after = rest.split(end)
    text = before + start + "\n" + "\n".join(lines) + "\n" + end + after
if "--write" in sys.argv:
    readme.write_text(text)
elif readme.read_text() != text:
    raise SystemExit("README tables differ from the recorded run")
