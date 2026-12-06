# RibozymeCleavage

Research workspace for context-dependent CPEB3 ribozyme cleavage, mechanistic assay modeling and RNA representation learning.

## Setup (Python 3.12)

Choose one:
```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -U pip
python -m pip install -e '.[dev,ml]'
```
Or:
```bash
conda env create -f environment.yml
conda activate ribozyme-cleavage
python -m pip install -e '.[dev,ml]'
```

For a platform-specific PyTorch build, use https://pytorch.org/get-started/locally/ before installing the extras. mRNABench base installation is for datasets/evaluation; model extras may require Linux/CUDA and compilation. See https://github.com/morrislab/mRNABench and https://taykhoomdalal.github.io/mRNABench/docs/quickstart/. Do not install CUDA model extras on macOS by default.

```bash
python scripts/check_env.py
pytest
jupyter lab
```

To keep benchmark weights and data local:
```bash
export MRNA_BENCH_DATA_PATH="$PWD/.local/mrnabench/data"
export MRNA_BENCH_MODEL_WEIGHTS_PATH="$PWD/.local/mrnabench/weights"
```

## Data

See [data documentation](data/README.md). The compiled well-level CSV is checked in; use `from ribozyme_cleavage.data import load_well_results` and call `load_well_results()` from the repository root. Original archives and gel images are located in Drive and linked in the data documentation but are not yet checked in. Place the curated archives and images in `data/raw/schaffter_cpeb3/` and run:

```bash
python scripts/prepare_data.py
```

Then use `ribozyme_cleavage.data.iter_workbooks` and `read_sheet` for pandas access. No sequence-to-function labels or cleavage fractions are inferred by this import. Keep raw measurements immutable; derive assay-specific targets only after checking controls and experimental conditions.

`notebooks/` is for exploration; reusable code goes in `src/ribozyme_cleavage/`. Generated files and checkpoints stay out of version control. The MIT license applies to project code, not necessarily third-party data.

## Notebook guide

- `notebooks/linear_cleavage.ipynb`: original assay reconstruction, frozen embedding geometry, supervised projections, pooling experiments and sigmoid head (preserved for reproducibility).
- `notebooks/rnafm_native_outputs.ipynb`: standalone frozen-model attention and masked nucleotide compatibility experiments. Reuses the existing RNA-FM checkpoint and IVT targets; no downstream training. The default masked-score window evaluates 32 positions per construct, with a full-sequence option.

- `notebooks/bayesian_cleavage_transfer.ipynb`: frozen NucleicBERT raw-score cross-family diagnostic (unused Bayesian sections removed; filename retained). Run `python scripts/setup_fitness.py` for the pinned source and official 4.9 GB checkpoint; install `transformers pytorch-lightning torchmetrics` if missing. See notebook for score semantics, padding and transfer caveats.

- `notebooks/nucleicbert_original_phylo.ipynb`: source-assay positive control using the original Beck/Bendixsen CPEB3 phylogenetic library, full 69-nt sequences and checked replicate labels. Exact benchmark split remains unknown; this is not held-out reproduction. The earlier RNAGym diagnostic is retained in Git history only.

### NucleicBERT checkpoint provenance

The verified working positive control pairs Zenodo record 16989562 (v1, MD5 f13a46029a02d37077b5360e6a7dadc6) with upstream revision 7eb076753bbe951ce128c49accb38d370462aaee (September 2, 2025). The December 4, 2026 encoder changed its attention-mask operation and is incompatible with our established v1 baseline. All active fitness notebooks now use the same pinned loader. Run `python scripts/setup_fitness.py` after pulling, even if the checkpoint is already downloaded; it checks out the historical source and reuses existing verified weights. Restart the kernel after the source migration. The transfer notebook uses a revision-specific score cache; older scores remain on disk for provenance but are never read by the new notebook.

- `notebooks/nucleicbert_cpeb3_context.ipynb`: CPEB3-only reference-aligned 69-nt domains, controlled source-variant flank grafts, shuffled and PAD-relocation controls, and native domain/flank swaps. No fitted parameters; only native diagonal IVT activities are measured.

The CPEB3 context notebook also includes a frozen positional-ID intervention (section 5), with a joint token/position permutation control and separately cached real/shuffled flank predictions. This is an exploratory intervention, not validated relative-position encoding.

- `notebooks/structural_ensembles.ipynb`: independent ViennaRNA equilibrium structure analysis for all eight IVT transcripts, base-pair probability maps, marginal entropy, sampled cluster medoids, G3/G5 difference maps, and terminator sensitivity. Install with `python -m pip install 'ViennaRNA>=2.7,<3'`. Pseudoknots and cotranscriptional kinetics are not represented; these are not catalytic occupancy estimates.
