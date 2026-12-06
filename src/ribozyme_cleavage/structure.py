"""Equilibrium, pseudoknot-free RNA secondary-structure diagnostics."""
from dataclasses import dataclass
import numpy as np


def pairs(dot):
    """Zero-based pairs in a standard, single-strand dot-bracket structure."""
    stack, result = [], []
    for i, c in enumerate(dot):
        if c == "(":
            stack.append(i)
        elif c == ")" and stack:
            result.append((stack.pop(), i))
        elif c != ".":
            raise ValueError("Unbalanced or unsupported dot-bracket notation")
    if stack:
        raise ValueError("Unbalanced dot-bracket notation")
    return sorted(result)


def pairing_statistics(p):
    """Per-base unpaired probability and partner-state entropy (nats)."""
    p = np.asarray(p, dtype=float)
    if (p.ndim != 2 or p.shape[0] != p.shape[1] or not np.isfinite(p).all()
        or not np.allclose(p, p.T) or not np.allclose(np.diag(p), 0)
        or np.any(p < 0) or np.any(p.sum(axis=1) > 1+1e-6)):
        raise ValueError("Invalid symmetric base-pair probability matrix")
    u = np.maximum(0, 1-p.sum(axis=1))
    probs = np.column_stack([p, u])
    logs = np.zeros_like(probs)
    np.log(probs, out=logs, where=probs>0)
    return u, -(probs*logs).sum(axis=1)


@dataclass
class Ensemble:
    sequence: str
    temperature: float
    mfe_structure: str
    mfe: float
    free_energy: float
    centroid: str
    centroid_distance: float
    mean_bp_distance: float
    bpp: np.ndarray
    unpaired: np.ndarray
    entropy: np.ndarray
    samples: tuple
    mfe_probability: float


def fold(sequence, temperature=37., n_samples=400, seed=42):
    """Use ViennaRNA default RNA energy parameters at the specified temperature."""
    import RNA
    s = sequence.upper().replace("T","U")
    if not s or set(s)-set("ACGU") or n_samples<0:
        raise ValueError("Expected unambiguous RNA and nonnegative sample count")
    md = RNA.md()
    md.temperature = float(temperature)
    md.uniq_ML = 1
    md.compute_bpp = 1
    fc = RNA.fold_compound(s, md)
    ss, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, free = fc.pf()
    if not np.isfinite([mfe,free]).all():
        raise RuntimeError("Invalid partition function")
    raw = np.asarray(fc.bpp(), dtype=float)
    if raw.shape != (len(s)+1,len(s)+1):
        raise RuntimeError("Unexpected ViennaRNA base-pair matrix shape")
    # bpp() default returns a 1-based upper-triangular matrix.
    upper = np.triu(raw[1:,1:],1)
    p = upper + upper.T
    u, entropy = pairing_statistics(p)
    centroid, dist = fc.centroid()
    RNA.init_rand(int(seed))
    samples = tuple(fc.pbacktrack(int(n_samples))) if n_samples else ()
    if len(samples)!=n_samples or any(not isinstance(t,str) or len(t)!=len(s) for t in samples):
        raise RuntimeError("Incomplete Boltzmann sample")
    for t in samples:
        pairs(t)
    rt = 0.00198720425864083*(273.15+temperature)
    return Ensemble(s,float(temperature),ss,float(mfe),float(free),centroid,float(dist),
                    float(fc.mean_bp_distance()),p,u,entropy,samples,
                    float(np.clip(np.exp((free-mfe)/rt),0,1)))


def region_metrics(ensemble, start, stop):
    """Expected pair counts, not probability of a functional conformation."""
    p=ensemble.bpp
    if not 0<=start<stop<=len(p):
        raise ValueError("Invalid core bounds")
    core=np.arange(start,stop)
    flank=np.r_[np.arange(start),np.arange(stop,len(p))]
    return dict(core_internal_pairs=float(p[np.ix_(core,core)].sum()/2),
                core_5prime_pairs=float(p[np.ix_(core,np.arange(start))].sum()),
                core_3prime_pairs=float(p[np.ix_(core,np.arange(stop,len(p)))].sum()),
                core_flank_pairs=float(p[np.ix_(core,flank)].sum()),
                core_flank_fraction=float(p[np.ix_(core,flank)].sum()/len(core)),
                core_mean_entropy=float(ensemble.entropy[core].mean()),
                core_mean_unpaired=float(ensemble.unpaired[core].mean()))


def sample_clusters(samples, cutoff=10):
    """Average-linkage clustering by symmetric-difference base-pair distance.

    Frequencies estimate equilibrium cluster mass from independent samples.
    Cluster medoid minimizes summed distance to sampled members. The cutoff
    is descriptive and does not identify kinetic basins.
    """
    from scipy.sparse import csr_matrix
    from scipy.cluster.hierarchy import linkage, fcluster
    from scipy.spatial.distance import squareform
    if not samples or cutoff<0:
        raise ValueError("Expected samples and nonnegative distance cutoff")
    encoded=[pairs(s) for s in samples]
    universe={p:i for i,p in enumerate(sorted(set().union(*map(set,encoded))))}
    rows,cols=[],[]
    for i,ps in enumerate(encoded):
        rows.extend([i]*len(ps))
        cols.extend(universe[p] for p in ps)
    x=csr_matrix((np.ones(len(rows),dtype=np.int32),(rows,cols)),shape=(len(samples),len(universe)))
    counts=np.asarray(x.sum(axis=1)).ravel()
    d=counts[:,None]+counts[None,:]-2*(x@x.T).toarray()
    labels=fcluster(linkage(squareform(d,checks=True),method="average"),cutoff,criterion="distance") if len(samples)>1 else np.ones(1,dtype=int)
    result=[]
    for label in np.unique(labels):
        idx=np.flatnonzero(labels==label)
        within=d[np.ix_(idx,idx)]
        medoid=idx[np.argmin(within.sum(axis=1))]
        result.append(dict(structure=samples[medoid],count=len(idx),fraction=len(idx)/len(samples),
                           mean_distance=float(within.mean())))
    return sorted(result,key=lambda r:-r["count"])


def plot_arcs(ax, sequence, dot, core=None, title=None, probabilities=None):
    """Position-aligned secondary structure arc diagram."""
    from matplotlib.patches import Arc
    n=len(sequence)
    if len(dot)!=n:
        raise ValueError("Sequence/structure length mismatch")
    if core is not None:
        ax.axvspan(core[0]+.5,core[1]+.5,color="gray",alpha=.12)
    ax.hlines(0,1,n,color="0.55",lw=.7)
    max_height=1
    for i,j in pairs(dot):
        span=j-i
        color="tab:blue"
        if core is not None and ((core[0]<=i<core[1]) != (core[0]<=j<core[1])):
            color="tab:orange"
        alpha=.85 if probabilities is None else .2+.8*probabilities[i,j]
        ax.add_patch(Arc(((i+j)/2+1,0),span,span,theta1=0,theta2=180,
                         color=color,alpha=alpha,lw=1.1))
        max_height=max(max_height,span/2)
    ax.set(xlim=(.5,n+.5),ylim=(-1,max_height+2),yticks=[],title=title or "")
    ax.spines[["top","right","left"]].set_visible(False)
