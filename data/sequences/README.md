# Construct sequences

Primary source: Alperovich et al. (2025), Supplemental File S1.xlsx, sheet `eBlock DNA`, column C, rows 4, 7, 10, 13, 16, 19, 22, 25; https://doi.org/10.1261/rna.080243.124.

`cpeb3_constructs.csv` (legacy filename) now contains all eight active IVT constructs. The `sequence` column is the coding strand between the T7 promoter motif TAATACGACTCACTATA and shared terminator motif AGCATAACCCCTTGGGGCCTCTAAACGGGTCTTGAGGGGTTTTTTG, converted T→U. The alternate `sequence_with_terminator` retains that entire uppercase terminator region, not a measured termination endpoint. Lowercase cloning flanks are excluded from both representations. G1h* is normalized to G1h for joining. G2h starts GAC, not GGG; preserve the original sequence.

The four original plasmid inserts (G1, G2, G3, G5) match the S1 pre-terminator regions exactly. `plasmid_constructs.csv` and its extraction script remain as independent provenance. The primary notebook now joins all eight S1-derived records. Exact RNA 3′ ends are not experimentally verified here.
