import numpy as np
from ribozyme_cleavage import data

def test_reconstructed_cleavage():
    result = data.estimate_cleavage_fractions(data.load_well_results())
    assert len(result) == 8
    np.testing.assert_allclose(result["fraction_intact"], [
        .7092342593, .7229662594, .0591013302, .1047725520,
        .7379869062, .8092551488, .1927319269, .2631576801
    ], atol=1e-8)
    np.testing.assert_allclose(result["sigma_fraction"], [
        .1226245595, .0919037743, .0076217151, .0173596948,
        .1422976875, .1829538553, .0294938485, .0506323906
    ], atol=1e-8)
