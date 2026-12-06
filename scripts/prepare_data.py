"""Validate curated inputs, extract archives, and record their checksums."""
from pathlib import Path
import hashlib
import json
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/raw/schaffter_cpeb3"
OUT = ROOT / "data/interim/schaffter_cpeb3"
EXPECTED = (
    "Schaffter_Fig3C_CPEB3_qPCR.zip",
    "Schaffter_FigS11_CPEB3_qPCR.zip",
    "Figure3_G1h_gel.png",
    "Figure3_G2h_gel.png",
    "Schaffter_FigS21_CPEB3_gel.zip",
)

def main():
    missing = [name for name in EXPECTED if not (RAW / name).is_file()]
    if missing:
        raise SystemExit("Missing source files: " + ", ".join(missing))
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = []
    for name in EXPECTED:
        source = RAW / name
        manifest.append({"file": name, "sha256": hashlib.file_digest(source.open("rb"), "sha256").hexdigest(), "bytes": source.stat().st_size})
        if source.suffix == ".zip":
            target = OUT / source.stem
            target.mkdir(exist_ok=True)
            with zipfile.ZipFile(source) as archive:
                for member in archive.infolist():
                    destination = (target / member.filename).resolve()
                    if not destination.is_relative_to(target.resolve()):
                        raise ValueError(f"Unsafe archive path: {member.filename}")
                archive.extractall(target)
        else:
            shutil.copy2(source, OUT / name)
    (OUT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(f"Prepared {len(manifest)} source files in {OUT}")

if __name__ == "__main__":
    main()
