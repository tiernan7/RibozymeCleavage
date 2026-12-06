"""Extract the annotated pre-terminator RNA insert from original active plasmids.

This is a sequence proxy, not a claim about the exact cellular RNA 3' end
or identity with the IVT template. Coordinates are 1-based inclusive.
"""
import csv
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONSTRUCTS = ("G1", "G2", "G3", "G5")


def extract_insert(path):
    text = path.read_text()
    features, origin = text.split("ORIGIN", 1)
    dna = re.sub(r"[^ACGTacgt]", "", origin.split("//", 1)[0]).upper()
    def bounds(label):
        matches = re.findall(r'misc_feature\s+(\d+)\.\.(\d+)\s+/label="' + label + '"', features)
        if len(matches) != 1:
            raise ValueError(f"Expected one forward {label} in {path}")
        return tuple(map(int, matches[0]))
    p0, p1 = bounds("T7 promoter")
    t0, t1 = bounds("T7 terminator")
    if not (1 <= p0 <= p1 < t0 <= t1 <= len(dna)):
        raise ValueError(f"Invalid annotation coordinates: {path}")
    if dna[p0-1:p1] != "TAATACGACTCACTATA":
        raise ValueError(f"Unexpected promoter: {path}")
    seq = dna[p1:t0-1].replace("T", "U")
    if not seq.startswith("GGG") or len(seq) != 149:
        raise ValueError(f"Unexpected insert: {path}")
    return seq, p1+1, t0-1


def main():
    output = ROOT / "data/sequences/plasmid_constructs.csv"
    with output.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["construct", "sequence", "source", "start_1based", "end_1based", "sequence_kind"])
        for construct in CONSTRUCTS:
            path = ROOT / "references/schaffter/Plasmid sequences" / f"pET-{construct}.gb"
            seq, start, end = extract_insert(path)
            writer.writerow([construct, seq, path.relative_to(ROOT).as_posix(), start, end, "plasmid_insert_proxy"])
    print(output)


if __name__ == "__main__":
    main()
