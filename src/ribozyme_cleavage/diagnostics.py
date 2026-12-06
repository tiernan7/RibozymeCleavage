"""Exploratory diagnostics for frozen sequence representations."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr

METRICS = ('Euclidean', 'Manhattan', 'Cosine', 'Centered cosine', 'Correlation')
CORE_MOTIFS = {
    'HDV': 'GGGUCGGCAUGGCAUCUCCACCUCCUCGCGGUCCGACCUGGGCUACUUCGGUAGGCUAAGGGAG',
    'CPEB3': 'GGGGGCCACAGCAGAAGCGUUCACGUCGCAGCCCCUGUCAGAUUCUGGUGAAUCUGCGAAUUCUGCU',
}


def matrix(x):
    if hasattr(x, 'detach'):
        x = x.detach().cpu().numpy()
    x = np.asarray(x, dtype=np.float64)
    if x.ndim != 2 or min(x.shape) < 2 or not np.isfinite(x).all():
        raise ValueError('Expected a finite matrix with at least two rows and features')
    return x


def rho(a, b):
    a, b = np.asarray(a), np.asarray(b)
    valid = np.isfinite(a) & np.isfinite(b)
    a, b = a[valid], b[valid]
    if len(a) < 2 or np.ptp(a) == 0 or np.ptp(b) == 0:
        return np.nan
    return float(spearmanr(a, b).statistic)


def geometry(features, targets):
    x = matrix(features)
    y = np.asarray(targets, dtype=float)
    if y.shape != (len(x),) or not np.isfinite(y).all():
        raise ValueError('Expected one finite target per row')
    xc = x - x.mean(axis=0)
    u, s, _ = np.linalg.svd(xc, full_matrices=False)
    var = s**2
    explained = var / var.sum() if var.sum() else np.zeros_like(var)
    rank = np.linalg.matrix_rank(xc)
    scores = u * s
    distances = dict(zip(METRICS, [pdist(x, 'euclidean'), pdist(x, 'cityblock'),
        pdist(x, 'cosine'), pdist(xc, 'cosine'), pdist(x, 'correlation')]))
    dy = pdist(y[:, None], 'cityblock')
    return dict(scores=scores, singular_values=s, explained=explained, rank=rank,
                effective_rank=float(np.exp(-np.sum(explained[explained > 0] *
                    np.log(explained[explained > 0])))) if var.sum() else 0.,
                distances=distances, target_difference=dy,
                associations={k: rho(v, dy) for k,v in distances.items()},
                pc_rho=np.array([rho(scores[:,i], y) if i < rank else np.nan for i in range(len(s))]),
                norms=np.linalg.norm(x, axis=1))


def plot_geometry(features, labels, targets, name='Representation'):
    g = geometry(features, targets)
    labels = list(labels)
    if len(labels) != len(g['scores']):
        raise ValueError('Label count mismatch')
    pc = np.arange(1, len(g['explained'])+1)
    fig, ax = plt.subplots(2, 2, figsize=(11, 8), constrained_layout=True)
    fig.suptitle(name)
    sc = ax[0,0].scatter(*g['scores'][:,:2].T, c=targets, cmap='viridis', vmin=0, vmax=1)
    for label, (a,b) in zip(labels, g['scores'][:,:2]):
        ax[0,0].annotate(label, (a,b), xytext=(4,4), textcoords='offset points')
    ax[0,0].set(xlabel=f"PC1 ({g['explained'][0]:.1%})", ylabel=f"PC2 ({g['explained'][1]:.1%})", title='Centered PCA')
    fig.colorbar(sc, ax=ax[0,0], label='Cleavage')
    ax[0,1].bar(pc, g['explained']); ax[0,1].plot(pc, np.cumsum(g['explained']), 'o-')
    ax[0,1].set(title='Variance spectrum', xlabel='PC', ylabel='Fraction', xticks=pc)
    ax[1,0].bar(pc, np.abs(g['pc_rho']))
    ax[1,0].set(title='Absolute PC–cleavage Spearman rho', xlabel='PC', ylim=(0,1), xticks=pc)
    ax[1,1].bar(labels, g['norms']); ax[1,1].set(title='Embedding norms', ylabel='L2 norm')
    fig2, axes = plt.subplots(2,3, figsize=(13,8), constrained_layout=True)
    fig3, scat = plt.subplots(2,3, figsize=(13,7), constrained_layout=True)
    fig2.suptitle(name+' | distances'); fig3.suptitle(name+' | functional proximity (descriptive)')
    for a,b,(metric,values) in zip(axes.flat, scat.flat, g['distances'].items()):
        im = a.imshow(squareform(values), cmap='magma')
        a.set_xticks(range(len(labels)), labels, rotation=45); a.set_yticks(range(len(labels)), labels)
        a.set_title(metric); fig2.colorbar(im, ax=a)
        b.scatter(values, g['target_difference'], alpha=.8)
        b.set(xlabel=metric+' distance', ylabel='Absolute cleavage difference', title=f"Spearman rho = {g['associations'][metric]:.3f}")
    axes.flat[-1].axis('off'); scat.flat[-1].axis('off')
    return g, (fig,fig2,fig3)


def compare_representations(representations, targets):
    rows = []
    for name, features in representations.items():
        g = geometry(features, targets)
        rows.append(dict(representation=name, rank=g['rank'], effective_rank=g['effective_rank'],
                         PC1_variance=g['explained'][0], **g['associations']))
    return pd.DataFrame(rows).set_index('representation')


def plot_comparison(table):
    fig, ax = plt.subplots(figsize=(9,max(4,.4*len(table)+1)), constrained_layout=True)
    values = table[list(METRICS)].to_numpy()
    im = ax.imshow(values, cmap='coolwarm', vmin=-1, vmax=1, aspect='auto')
    ax.set_xticks(range(len(METRICS)), METRICS, rotation=30, ha='right'); ax.set_yticks(range(len(table)), table.index)
    for i,j in np.ndindex(values.shape):
        ax.text(j,i,f'{values[i,j]:.2f}',ha='center',va='center',fontsize=8)
    fig.colorbar(im, ax=ax, label='Distance–cleavage difference Spearman rho')
    return fig


def core_bounds(sequence):
    """Sequence-derived conserved core, not annotated full structural domain."""
    matches = [(k,sequence.index(m),sequence.index(m)+len(m)) for k,m in CORE_MOTIFS.items() if sequence.count(m)==1]
    if len(matches)!=1:
        raise ValueError('Expected exactly one conserved core motif')
    return matches[0]


def regional_representations(sequences, token_rows, flank=10):
    if len(sequences)!=len(token_rows) or flank<1:
        raise ValueError('Mismatched sequences or invalid flank width')
    out = {k:[] for k in ('full','core','5prime','3prime','core+flanks','flanks')}
    bounds=[]
    for seq,features in zip(sequences,token_rows):
        x=matrix(features)
        if len(x)!=len(seq):
            raise ValueError('Expected one row per nucleotide')
        family,start,stop=core_bounds(seq)
        lo,hi=max(0,start-flank),min(len(seq),stop+flank)
        regions=dict(full=x,core=x[start:stop],**{'5prime':x[:start],'3prime':x[stop:],
            'core+flanks':x[lo:hi],'flanks':np.concatenate([x[lo:start],x[stop:hi]])})
        for k,v in regions.items():
            if not len(v): raise ValueError(f'Empty region: {k}')
            out[k].append(v.mean(axis=0))
        bounds.append((family,start,stop))
    return {k:np.stack(v) for k,v in out.items()},bounds


def plot_token_pair(seq_a,seq_b,a,b,names=('A','B'),top_features=32):
    a,b=matrix(a),matrix(b)
    if a.shape!=b.shape or len(seq_a)!=len(seq_b) or len(a)!=len(seq_a):
        raise ValueError('Equal-length, position-matched sequences required')
    delta=b-a; positions=np.arange(1,len(a)+1)
    mutations=[i for i,(x,y) in enumerate(zip(seq_a,seq_b),1) if x!=y]
    _,start,stop=core_bounds(seq_a)
    selected=np.argsort(np.mean(delta**2,axis=0))[-top_features:][::-1]
    heat=delta[:,selected].T; limit=max(np.abs(heat).max(),1e-12)
    fig,axes=plt.subplots(2,1,figsize=(13,6),sharex=True,constrained_layout=True)
    axes[0].plot(positions,np.linalg.norm(delta,axis=1))
    axes[0].axvspan(start+.5,stop+.5,color='gray',alpha=.15,label='Conserved core')
    for i in mutations: axes[0].axvline(i,color='tab:red',linestyle=':')
    axes[0].legend(); axes[0].set(ylabel='L2 difference',title=f'{names[1]} minus {names[0]} | red lines: changed bases')
    im=axes[1].imshow(heat,aspect='auto',cmap='coolwarm',vmin=-limit,vmax=limit,extent=(.5,len(a)+.5,len(selected)-.5,-.5))
    axes[1].set_yticks(range(0,len(selected),4),selected[::4]); axes[1].set(xlabel='Nucleotide (1-based)',ylabel='Embedding dimension',title='Largest RMS-changing features')
    fig.colorbar(im,ax=axes[1],label='Signed embedding difference')
    return fig,pd.DataFrame({'position':mutations,names[0]:[seq_a[i-1] for i in mutations],names[1]:[seq_b[i-1] for i in mutations]})
