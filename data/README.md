# CPEB3 dataset

Source: Alperovich, Vasilyeva and Schaffter (2025), RNA 31:633–645, https://doi.org/10.1261/rna.080243.124, Supplementary File S3.

Expected curated files in raw/schaffter_cpeb3/:

| File | Contents |
|---|---|
| Schaffter_Fig3C_CPEB3_qPCR.zip | Four original qPCR workbooks, Fig. 3C |
| Schaffter_FigS11_CPEB3_qPCR.zip | Four original qPCR workbooks, Fig. S11 |
| Figure3_G1h_gel.png | Fig. 3B gel |
| Figure3_G2h_gel.png | Fig. 3B gel |
| Schaffter_FigS21_CPEB3_gel.zip | Supplemental TIFF gel, Fig. S21 |

G1h is G1h* in the paper. These are two constructs, not eight independent sequences. Results and Amplification Data are instrument-export sheets. No sequences or plasmids are included in the curated subset. Do not treat qPCR wells as independent sequence-level training examples.

Status: the Drive guide was recovered but none of the five binary files was visible in Drive search. No original data have been committed. Recover the exact files or obtain S3 from the publication and verify the selection. Raw and derived files are ignored by git until redistribution rights are checked. The project code license does not grant rights to the data.

Run scripts/prepare_data.py to extract each archive into a separate interim directory and generate a SHA-256 manifest. The script does not change source files.
