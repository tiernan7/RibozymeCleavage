"""Exact factorial contrasts for a three-substitution sequence cube.

Bits are ordered by ascending nucleotide position. Zero is the reference
allele, one the alternative. Contrasts are baseline-coded, not averaged
ANOVA effects. All calculations concern pretrained-model outputs.
"""
from itertools import product
import numpy as np
import pandas as pd

GENOTYPES = tuple("".join(bits) for bits in product("01", repeat=3))
TERMS = {"000": "baseline", "100": "m1", "010": "m2", "001": "m3",
         "110": "m1:m2", "101": "m1:m3", "011": "m2:m3", "111": "m1:m2:m3"}


def sequence_cube(reference, alternative):
    """Generate the eight exact sequences and the three zero-based positions."""
    if len(reference) != len(alternative) or set(reference + alternative) - set("ACGU"):
        raise ValueError("Expected equal-length unambiguous RNA sequences")
    positions = tuple(i for i, (a, b) in enumerate(zip(reference, alternative)) if a != b)
    if len(positions) != 3:
        raise ValueError("Expected exactly three substitutions")
    variants = {}
    for bits in GENOTYPES:
        seq = list(reference)
        for bit, pos in zip(bits, positions):
            if bit == "1":
                seq[pos] = alternative[pos]
        variants[bits] = "".join(seq)
    return variants, positions


def factorial_effects(values):
    """Mobius inversion on the Boolean cube, for scalar or array outputs."""
    if set(values) != set(GENOTYPES):
        raise ValueError("Expected exactly the eight three-bit genotypes")
    arrays = {k: np.asarray(v, dtype=np.float64) for k, v in values.items()}
    if len({v.shape for v in arrays.values()}) != 1 or not all(
        np.isfinite(v).all() for v in arrays.values()
    ):
        raise ValueError("All outputs must have the same finite shape")
    effects = {}
    for genotype in sorted(GENOTYPES, key=lambda k: (k.count("1"), k)):
        subsets = [k for k in effects if all(a <= b for a, b in zip(k, genotype))]
        effects[genotype] = arrays[genotype] - sum((effects[k] for k in subsets),
                                                   np.zeros_like(arrays[genotype]))
    return effects


def reconstruct(effects, genotype):
    """Reconstruct a model output by summing the terms active in a genotype."""
    if genotype not in GENOTYPES or set(effects) != set(GENOTYPES):
        raise ValueError("Invalid genotype or effect keys")
    return sum(effects[k] for k in GENOTYPES if all(a <= b for a, b in zip(k, genotype)))


def edge_preferences(variants, positions, profiles):
    """Read each of 12 masked allele preferences from cached profiles.

    Endpoints of an edge have identical input after masking the varied base,
    so their conditional log probabilities must agree (within numerical error).
    Positions are zero-based; profile positions are one-based.
    """
    if set(variants) != set(GENOTYPES) or set(profiles) != set(GENOTYPES) or len(positions) != 3:
        raise ValueError("Incomplete sequence cube")
    lookup = {k: p.set_index("position", verify_integrity=True) for k, p in profiles.items()}
    records = []
    for bit, pos in enumerate(positions):
        for low in GENOTYPES:
            if low[bit] != "0":
                continue
            high = low[:bit] + "1" + low[bit+1:]
            a, b = variants[low][pos], variants[high][pos]
            if a == b or variants[low][:pos]+variants[low][pos+1:] != variants[high][:pos]+variants[high][pos+1:]:
                raise ValueError("Invalid single-substitution edge")
            p, q = lookup[low].loc[pos+1], lookup[high].loc[pos+1]
            error = float(np.max(np.abs(p[list("ACGU")].to_numpy(float)-q[list("ACGU")].to_numpy(float))))
            records.append({"mutation": f"m{bit+1}", "position": pos+1,
                            "alleles": f"{a}>{b}", "from": low, "to": high,
                            "other_bits": low[:bit]+low[bit+1:],
                            "log_odds": float(p[b]-p[a]), "masked_endpoint_error": error})
    return pd.DataFrame(records)


def edge_context_effects(edges):
    """Baseline-coded two-factor effects on each mutation's conditional log odds."""
    rows = []
    for mutation, group in edges.groupby("mutation", sort=False):
        d = group.set_index("other_bits")["log_odds"].to_dict()
        if set(d) != {"00","01","10","11"}:
            raise ValueError("Expected four contexts per mutation")
        other = [f"m{i}" for i in range(1,4) if f"m{i}" != mutation]
        for term, value in [("baseline",d["00"]), (other[0],d["10"]-d["00"]),
                            (other[1],d["01"]-d["00"]),
                            (":".join(other),d["11"]-d["10"]-d["01"]+d["00"])]:
            rows.append({"mutation": mutation, "context_term": term, "log_odds_effect": value})
    return pd.DataFrame(rows)
