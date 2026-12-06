# CPEB3 measurements

Source: Alperovich, Vasilyeva and Schaffter (2025), DOI [10.1261/rna.080243.124](https://doi.org/10.1261/rna.080243.124), public Supplementary File S3. The code license does not relicense third-party data.

## Ready-to-read table

`processed/schaffter_cpeb3/Schaffter_CPEB3_qPCR_well_results.csv` is the previously compiled well-level export, preserved as retrieved from Drive. It contains source_workbook, figure, construct, workbook_replicate and instrument-export columns. G1h is G1h* in the paper. These are two constructs, not eight independent sequences. Wells are not independent sequence-level examples. No cleavage fractions, sequences or plasmids are inferred.

```python
import pandas as pd
df = pd.read_csv("data/processed/schaffter_cpeb3/Schaffter_CPEB3_qPCR_well_results.csv")
```

## Original measurements and full CSV exports

The original archives and gels are confirmed present in Drive. Download original files into `raw/schaffter_cpeb3/` and place the CSV export archive in `interim/schaffter_cpeb3/`. Binary contents are not yet committed.

| File | Location |
|---|---|
| Schaffter_Fig3C_CPEB3_qPCR.zip | [Drive download page](https://drive.google.com/file/d/1QFyxZ4H0AxqRomdn6pI-f3Ys9SDdIsIP/view) |
| Schaffter_FigS11_CPEB3_qPCR.zip | [Drive download page](https://drive.google.com/file/d/1_Lt1gRSnO2ulLEooZGWrxjK3QJ_0PrxN/view) |
| Schaffter_FigS21_CPEB3_gel.zip | [Drive download page](https://drive.google.com/file/d/1yiXbrpBe5clwXrIHrv_vXaqNIzEfPm1F/view) |
| Figure3_G1h_gel.png | [Drive download page](https://drive.google.com/file/d/1BhaxZ0wTyRjh6jxhnbeXxWVRBvzEKitn/view) |
| Figure3_G2h_gel.png | [Drive download page](https://drive.google.com/file/d/1iXPOvqyUpJgZZjxZhOLwDCGpz1x8ASQI/view) |
| Schaffter_CPEB3_CSV_exports.zip | [Drive download page](https://drive.google.com/file/d/1Ak2DOakp6XUP3ebOlBB_AeNMjMfQfJD_/view) |

Run `python scripts/prepare_data.py` after obtaining the five original inputs. It extracts archives and records SHA-256 checksums. Original workbooks are legacy XLS; use xlrd to read them. Results and Amplification Data sheets contain instrument exports.
