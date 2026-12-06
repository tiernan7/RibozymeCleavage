"""Small-data Bayesian calibration via deterministic two-dimensional quadrature."""
from dataclasses import dataclass
import numpy as np
from scipy.special import expit, logsumexp


@dataclass
class Posterior:
    intercept: np.ndarray
    slope: np.ndarray
    weights: np.ndarray
    center: float
    scale: float
    noise: float
    edge_mass: float

    def predict(self, scores):
        s = np.asarray(scores,dtype=float).reshape(-1)
        if not np.isfinite(s).all():
            raise ValueError("Nonfinite prediction scores")
        mean, lo, hi = [], [], []
        for x in (s-self.center)/self.scale:
            mu = expit(self.intercept+self.slope*x)
            mean.append(np.sum(mu*self.weights))
            idx = np.argsort(mu.ravel())
            cdf = np.cumsum(self.weights.ravel()[idx])
            lo.append(np.interp(.025,cdf,mu.ravel()[idx]))
            hi.append(np.interp(.975,cdf,mu.ravel()[idx]))
        return np.asarray(mean),np.asarray(lo),np.asarray(hi)


def fit(scores, targets, noise=.15, slope_sd=1., intercept_sd=1.5, null=False,
        grid_size=161):
    """Gaussian errors on measured construct means; bounded latent response.

    Raw fitness score is NOT a logit. Standardize within training data only.
    Prior b~N(0, intercept_sd^2), a~HalfNormal(slope_sd); null fixes a=0.
    Noise is a stated assumption, not estimated from two technical replicates.
    """
    s,y = np.asarray(scores,dtype=float),np.asarray(targets,dtype=float)
    if s.ndim!=1 or s.shape!=y.shape or not len(s) or not np.isfinite(s).all() or not np.isfinite(y).all():
        raise ValueError("Expected finite paired scalar scores and labels")
    if np.any((y<0)|(y>1)) or min(noise,slope_sd,intercept_sd)<=0 or grid_size<21:
        raise ValueError("Invalid targets or quadrature settings")
    center=float(s.mean())
    scale=float(s.std())
    if scale<1e-10:
        scale=1.
        null=True
    b = np.linspace(-6*intercept_sd,6*intercept_sd,grid_size)[:,None]
    a = np.array([[0.]]) if null else np.linspace(0,6*slope_sd,grid_size)[None,:]
    lp = -.5*(b/intercept_sd)**2-.5*(a/slope_sd)**2
    for x,t in zip((s-center)/scale,y):
        lp -= .5*((t-expit(b+a*x))/noise)**2
    # Trapezoidal quadrature weights; a=0 is a legitimate half-normal endpoint.
    wb=np.ones(len(b));wb[[0,-1]]=.5
    wa=np.ones(a.shape[1])
    if not null: wa[[0,-1]]=.5
    lp += np.log(wb[:,None]*wa[None,:])
    w=np.exp(lp-logsumexp(lp))
    edge=float(w[[0,-1],:].sum()+(w[:,-1].sum() if not null else 0))
    return Posterior(b,a,w,center,scale,noise,edge)


def leave_one_out(scores,targets,**kwargs):
    s,y=np.asarray(scores),np.asarray(targets)
    rows=[]
    for i in range(len(y)):
        train=np.arange(len(y))!=i
        p=fit(s[train],y[train],**kwargs)
        m,l,u=p.predict(s[i:i+1])
        rows.append((m[0],l[0],u[0]))
    return np.asarray(rows)
