import numpy as np
from ribozyme_cleavage import calibration as c


def test_posterior_and_no_leakage():
    s=np.linspace(-2,2,8)
    y=1/(1+np.exp(-s))
    p=c.fit(s,y)
    np.testing.assert_allclose(p.weights.sum(),1.)
    mean,lo,hi=p.predict(s)
    assert np.all(np.diff(mean)>=0)
    assert np.all((lo<=mean)&(mean<=hi))
    a=c.leave_one_out(s,y)
    y[0]=.9
    b=c.leave_one_out(s,y)
    np.testing.assert_allclose(a[0],b[0])


def test_constant_score_and_null():
    s=np.ones(8);y=np.linspace(.1,.9,8)
    p=c.fit(s,y)
    assert p.slope.size==1
    m,_,_=p.predict([0,1,2])
    np.testing.assert_allclose(m,m[0])
