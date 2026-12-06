import numpy as np
import pytest
from ribozyme_cleavage import structure as s


def test_pairs_and_partner_entropy():
    assert s.pairs("((..))")==[(0,5),(1,4)]
    with pytest.raises(ValueError):
        s.pairs("(()")
    p=np.array([[0,.5],[.5,0.]])
    u,h=s.pairing_statistics(p)
    np.testing.assert_allclose(u,.5)
    np.testing.assert_allclose(h,np.log(2))


def test_sample_clusters():
    ss=["((..))","((..))","......"]
    clusters=s.sample_clusters(ss,cutoff=0)
    assert [r["count"] for r in clusters]==[2,1]
    assert clusters[0]["structure"]==ss[0]


def test_vienna_smoke():
    pytest.importorskip("RNA")
    e=s.fold("GGGAAACCC",n_samples=12)
    assert e.bpp.shape==(9,9)
    assert len(e.samples)==12
    assert np.all(e.unpaired>=0)
    assert e.free_energy<=e.mfe+1e-5
    assert 0<=e.mfe_probability<=1
    assert s.region_metrics(e,2,7)["core_flank_pairs"]>=0
