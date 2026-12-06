# Complete Alperovich et al. study
Paper DOI: https://doi.org/10.1261/rna.080243.124
Data: Samuel Schaffter, 2025, https://doi.org/10.5281/zenodo.14918362 (CC BY 4.0).
Archive inventory: https://zenodo.org/records/14918362/preview/Supplementary%20File%20S3.zip?include_deleted=0

Run from repository root:
```sh
python scripts/fetch_full_supplement.py
```

This retrieves the entire 407.9 MB original archive, including all measurement workbooks, original analysis code, gels and GenBank plasmids. The archive is retained locally rather than duplicated in Git history.

## Inventory verified against Zenodo listing

- Figure 3: G1–G6 and G1h/G2h, two workbooks per construct (16).
- Figure 4: G1, G2, G3, G5, two runs each, plus controls (9).
- Figure 2: 37C with/without BO, 50C with BO (3).
- Supplemental S11: G1h/G2h, two runs each (4).
- Supplemental S4–S9: eight workbooks.
- GenBank plasmids: pET-C1, C2, G1, G2, G3, G5, U1, U2, U3, U5.
- Original gel images, experiment path spreadsheet, and analysis scripts.

The six HDV constructs are Figure 3A (not Figure 1). Figure 1 includes a gel image. The existing CPEB3 estimator is validated only for Figure 3C/S11. Do not assume that HDV primer/sample labels or cellular measurement protocols are identical. Use Figure3A.py and Figure4B.py from the authors to verify those mappings before deriving training labels. Full active transcript sequences require Supplemental File S1 or verified template annotation; plasmids are not automatically equivalent to transcribed RNA.

Status: archive listing verified, but archive bytes could not be retrieved in the assistant runtime. Only the earlier CPEB3 CSV is currently committed. No additional measurements or sequences have been fabricated.
