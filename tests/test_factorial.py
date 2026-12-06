import numpy as np
import pandas as pd
from ribozyme_cleavage import factorial as f


def test_cube_and_exact_factorial_reconstruction():
    variants, positions = f.sequence_cube("AACGUU","AGUAUU")
    assert positions == (1,2,3)
    assert variants["000"] == "AACGUU"
    assert variants["111"] == "AGUAUU"
    assert len(set(variants.values())) == 8
    def value(k):
        a,b,c = map(int,k)
        return np.array([2+a-3*b+4*a*c+7*a*b*c, b*c])
    values = {k:value(k) for k in f.GENOTYPES}
    effects = f.factorial_effects(values)
    np.testing.assert_allclose(effects["101"],[4,0])
    np.testing.assert_allclose(effects["111"],[7,0])
    np.testing.assert_allclose(effects["011"],[0,1])
    for k in f.GENOTYPES:
        np.testing.assert_allclose(f.reconstruct(effects,k),values[k])


def test_edges_and_contexts():
    variants, positions = f.sequence_cube("AACGUU","AGUAUU")
    profiles = {}
    for k,seq in variants.items():
        records=[]
        for j,pos in enumerate(positions):
            other = [int(bit) for i,bit in enumerate(k) if i!=j]
            odds = 1+2*other[0]-3*other[1]+5*other[0]*other[1]
            record = {"position":pos+1,**dict.fromkeys("ACGU",-10.)}
            record[variants["000"][pos]] = -6.
            record[variants["111"][pos]] = -6.+odds
            records.append(record)
        profiles[k] = pd.DataFrame(records)
    edges=f.edge_preferences(variants,positions,profiles)
    assert len(edges)==12
    assert edges.masked_endpoint_error.max()==0
    effects=f.edge_context_effects(edges)
    np.testing.assert_allclose(effects[effects.mutation=="m1"].log_odds_effect,[1,2,-3,5])
