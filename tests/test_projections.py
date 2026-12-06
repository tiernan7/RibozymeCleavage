import numpy as np
from ribozyme_cleavage import projections as p


def test_ranked_pca_and_transform():
    rng = np.random.default_rng(42)
    u, _ = np.linalg.qr(np.column_stack([np.ones(12), rng.normal(size=(12,3))]))
    X = u[:,1:] * [10,3,.1]
    y = u[:,3]
    model = p.fit_pca(X,y,k=1)
    assert model.details["pc_indices"].tolist() == [3]
    np.testing.assert_allclose(model.transform(X)[:,0], .1*y, atol=1e-12)
    assert model.transform(X[:1]).shape == (1,1)


def test_cca_and_pls_match_direct_algebra():
    rng = np.random.default_rng(4)
    X = rng.normal(size=(8,20))
    y = rng.normal(size=8)
    xc, yc = X-X.mean(0),y-y.mean()
    alpha = .01
    model = p.fit_supervised(X,y,relative_alpha=alpha)
    w = np.linalg.solve(xc.T@xc + model.details["alpha"]*np.eye(X.shape[1]),xc.T@yc)
    np.testing.assert_allclose(model.directions[:,0],w/np.linalg.norm(w),atol=1e-10)
    pls = p.fit_supervised(X,y,method="pls")
    w = xc.T@yc
    np.testing.assert_allclose(pls.directions[:,0],w/np.linalg.norm(w))
    unregularized = p.fit_supervised(X,y,relative_alpha=0)
    assert p.association(unregularized.transform(X)[:,0],y) > .999999


def test_heldout_target_cannot_affect_its_prediction():
    rng = np.random.default_rng(3)
    X,y = rng.normal(size=(8,640)),rng.uniform(size=8)
    fitters={"PCA":lambda a,b:p.fit_pca(a,b,k=2),
             "CCA":lambda a,b:p.fit_supervised(a,b)}
    _,a,_ = p.evaluate_projections(X,y,fitters)
    y[0] += 2
    _,b,_ = p.evaluate_projections(X,y,fitters)
    np.testing.assert_allclose(a[a.construct==0].held_out,b[b.construct==0].held_out)
