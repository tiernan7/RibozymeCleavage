import sys
from importlib.metadata import version, PackageNotFoundError

print(sys.version)
for package in ("ribozyme-cleavage", "numpy", "pandas", "torch", "mrna-bench"):
    try:
        print(package, version(package))
    except PackageNotFoundError:
        print(package, "not installed")
import torch
import mrna_bench
print("CUDA:", torch.cuda.is_available())
print("MPS:", torch.backends.mps.is_available())
