#!/usr/bin/env python3
"""Download the official model and pinned source checkout; no dependency installs."""
import hashlib
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT / ".local" / "nucleicbert"
SOURCE = BASE / "source"
CKPT = BASE / "fitness.ckpt"
REV = "7eb076753bbe951ce128c49accb38d370462aaee"
MD5 = "f13a46029a02d37077b5360e6a7dadc6"
URL = "https://zenodo.org/records/16989562/files/fitness.ckpt?download=1"


def digest(path):
    h = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8*1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    BASE.mkdir(parents=True,exist_ok=True)
    if not SOURCE.exists():
        subprocess.run(["git","clone","https://github.com/KIT-MBS/NucleicBERT.git",str(SOURCE)],check=True)
    # Pin the source contemporaneous with the v1 checkpoint, not the newer encoder.
    subprocess.run(["git","-C",str(SOURCE),"checkout","--detach",REV],check=True)
    print("Pinned historical encoder:",REV)
    if CKPT.exists():
        if digest(CKPT)!=MD5:
            raise ValueError(f"Invalid existing checkpoint: {CKPT}; remove or relocate before retrying")
        print("Verified existing checkpoint:",CKPT)
        return
    temp = CKPT.with_suffix(".ckpt.part")
    print("Downloading official fitness checkpoint (~4.9 GB); partial data kept locally.")
    subprocess.run(["curl","--fail","--location","--retry","3","--continue-at","-","--output",str(temp),URL],check=True)
    if digest(temp)!=MD5:
        raise ValueError(f"Checksum failed: {temp}; remove partial file and retry")
    temp.replace(CKPT)
    print("Verified:",CKPT)


if __name__ == "__main__":
    main()
