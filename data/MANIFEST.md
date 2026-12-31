# US Treasury nominal zero yields

[Board of Governors, Gürkaynak, Sack and Wright nominal yield curve](https://www.federalreserve.gov/data/nominal-yield-curve.htm), [Board CSV](https://www.federalreserve.gov/data/yield-curve-tables/feds200628.csv). Staff research estimates subject to revision. Vintage identified by the staged snapshot through 2026-12-18. The archive supplies no independent release timestamp.

Run `/tmp/sota-venv/bin/python scripts/extract.py` at repository root. Skip nine preamble lines, project Date and SVENY01 through SVENY30 without reformatting field values, preserve NA and row order, write LF CSV and gzip with zero mtime. Gzip bytes can vary by compressor version. Rates are continuously compounded annual **percent**, at integer years. 1961-06-14 through 2026-12-18 inclusive. Counts exclude headers.

| File | Rows × columns | SHA-256 |
|---|---:|---|
| /tmp/sota-data/feds200628.csv.gz | 17,093 × 100 | `7bef895bfc687ab9ac9c801cc6548c934a184d08b7abc4a662ec8e9199eaa0e5` |
| data/gsw.csv.gz | 17,093 × 31 | `cef455b845479bfc234d89ed2e5cc25f597b2e82bbe0f345a3aaab0755e64357` |
| decompressed extract | 17,093 × 31 | `46288fdd176333d0019fa4525e19dd4447fc883589b75d0d85c3d87b8c280b01` |

The fixed-grid historical run uses 10,252 complete rows (307,560 yields). The other rows have 0, 7, 10, 15 or 20 reported tenors. No imputation. These are fitted Treasury curves, not individual bond trades or credit quotes.
