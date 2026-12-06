# Construct sequences

Source: Alperovich et al. (2025), https://doi.org/10.1261/rna.080243.124; original data https://doi.org/10.5281/zenodo.14918362.

`plasmid_constructs.csv` contains four reproducible 149-nt RNA insert proxies extracted from pET-G1/G2/G3/G5, bases 2862–3010 inclusive. The annotated T7 promoter ends immediately before the initiating GGG; the terminator begins at 3011. The terminator is excluded, although its sequence may be transcribed in cells. These are not verified exact IVT or cellular transcript sequences. Regenerate with `python scripts/extract_plasmid_sequences.py`.

`cpeb3_constructs.csv` is reserved for verified IVT template sequences and remains empty. G4, G6, G1h and G2h have no corresponding active plasmid in S3. The notebook explicitly reports unmatched constructs instead of failing or inventing sequences.
