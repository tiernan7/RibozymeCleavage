"""Download the complete, attributed original study archive and verify its checksum."""
from pathlib import Path
import hashlib
import shutil
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DEST = ROOT / "data/raw/schaffter_full"
URL = "https://zenodo.org/records/14918362/files/Supplementary%20File%20S3.zip?download=1"
MD5 = "5d974625116baf6716273d6443e22de9"

def main():
    DEST.mkdir(parents=True, exist_ok=True)
    archive = DEST / "Supplementary File S3.zip"
    if not archive.exists():
        temp = archive.with_suffix(".part")
        with urllib.request.urlopen(URL, timeout=120) as response, temp.open("wb") as out:
            shutil.copyfileobj(response, out)
        with temp.open("rb") as source:
            if hashlib.file_digest(source, "md5").hexdigest() != MD5:
                raise ValueError("Downloaded archive checksum mismatch")
        temp.rename(archive)
    with archive.open("rb") as source:
        if hashlib.file_digest(source, "md5").hexdigest() != MD5:
            raise ValueError("Archive checksum mismatch")
    extracted = DEST / "extracted"
    extracted.mkdir(exist_ok=True)
    with zipfile.ZipFile(archive) as z:
        for item in z.infolist():
            if not (extracted / item.filename).resolve().is_relative_to(extracted.resolve()):
                raise ValueError(f"Unsafe archive path: {item.filename}")
        z.extractall(extracted)
    print(f"Verified complete supplement: {extracted}")

if __name__ == "__main__":
    main()
