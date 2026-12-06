import numpy as np
from ribozyme_cleavage import readouts as r
from ribozyme_cleavage.diagnostics import CORE_MOTIFS


def test_pooling_and_window():
    seq = "A"*30 + CORE_MOTIFS["HDV"] + "U"*30
    rng = np.random.default_rng(7)
    rows = [rng.normal(size=(len(seq),640)) for _ in range(8)]
    x = r.fixed_readouts([seq]*8, rows)
    assert x["Window positional"].shape == (8,20480)
    loss = r.pooling_loss(rows[0][-46:-14],rows[1][-46:-14])
    np.testing.assert_allclose(np.linalg.norm(x["Window positional"][0]-x["Window positional"][1]),loss["positional_RMS"])
    assert loss["pooled_L2"] <= loss["mean_local_L2"] <= loss["positional_RMS"]
    a = np.zeros((2,2))
    b = np.array([[1.,0.],[-1.,0.]])
    assert r.pooling_loss(a,b)["coherence"] == 0.


def test_dual_ridge_and_no_heldout_label_leakage():
    rng = np.random.default_rng(7)
    q,v,t = rng.normal(size=(7,5)),rng.normal(size=(2,5)),rng.normal(size=7)
    z = q-q.mean(0)
    alpha = np.linalg.svd(z,compute_uv=False)[0]**2
    expected = t.mean()+(v-q.mean(0))@np.linalg.solve(z.T@z+alpha*np.eye(5),z.T@(t-t.mean()))
    np.testing.assert_allclose(r.ridge_predict(q,t,v),expected)
    x,y = {"test":rng.normal(size=(8,640))},rng.uniform(size=8)
    _,a = r.compare(x,y,list("ABCDEFGH"))
    y[0] += 1
    _,b = r.compare(x,y,list("ABCDEFGH"))
    np.testing.assert_allclose(a[a.construct=="A"].held_out,b[b.construct=="A"].held_out)
