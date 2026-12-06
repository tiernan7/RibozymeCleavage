import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from ribozyme_cleavage import diagnostics as d, data


def test_geometry_and_plots():
    rng = np.random.default_rng(7)
    x, y = rng.normal(size=(8,640)), rng.uniform(size=8)
    g, figs = d.plot_geometry(x, list("ABCDEFGH"), y)
    assert g["rank"] == 7
    assert len(g["distances"]["Euclidean"]) == 28
    for fig in figs:
        fig.canvas.draw()
    t = d.compare_representations({"x": x, "scaled": 2*x}, y)
    np.testing.assert_allclose(t.loc["x"], t.loc["scaled"])
    d.plot_comparison(t).canvas.draw()
    plt.close("all")


def test_regions_and_pair():
    table = data.load_construct_sequences()
    seqs = table.sequence.tolist()
    rows = [np.random.default_rng(i).normal(size=(len(s),640)) for i,s in enumerate(seqs)]
    regional, bounds = d.regional_representations(seqs, rows)
    assert regional["core"].shape == (8,640)
    assert all(start < stop for _,start,stop in bounds)
    a,b = [table.construct.tolist().index(k) for k in ("G3","G5")]
    fig, mutations = d.plot_token_pair(seqs[a],seqs[b],rows[a],rows[b],names=("G3","G5"))
    assert len(mutations) > 0
    fig.canvas.draw()
    plt.close("all")
