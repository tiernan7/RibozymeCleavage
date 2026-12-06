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

- `notebooks/bayesian_cleavage_transfer.ipynb`: frozen NucleicBERT CPEB3 fitness checkpoint and two-parameter Bayesian calibration. Run `python scripts/setup_fitness.py` for the pinned source and official 4.9 GB checkpoint; install `transformers pytorch-lightning torchmetrics` if missing. See notebook for score semantics, padding and transfer caveats.

- `notebooks/nucleicbert_positive_control.ipynb`: source-assay positive control using the Beck CPEB3 dataset from RNAGym (small parquet download, requires pyarrow if not already installed). Checks exact upstream tokenization and forward parity before scoring 24 variants. The original NucleicBERT held-out split is not available in the pinned source; this is not a held-out reproduction. Reuses the existing fitness checkpoint.
