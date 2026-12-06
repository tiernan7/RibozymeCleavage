import pytest
from ribozyme_cleavage.position_probe import anchored_ids, score_with_positions


def test_position_layout():
    p=anchored_ids(12,3,2,1)
    assert p==[0,5,6,1,2,3,7,4,8,9,10,11]
    assert sorted(p)==list(range(12))
    with pytest.raises(ValueError):
        anchored_ids(5,3,1,0)


def test_permutation_and_hook_cleanup():
    torch=pytest.importorskip('torch')
    nn=torch.nn
    from types import SimpleNamespace
    class Position(nn.Module):
        def __init__(self):
            super().__init__()
            self.pembd=nn.Embedding(12,8)
        def forward(self,x):
            return x+self.pembd(torch.arange(x.shape[1],device=x.device)[None,:])
    class Encoder(nn.Module):
        def __init__(self):
            super().__init__()
            self.embedding=nn.Module()
            self.embedding.token=nn.Embedding(10,8)
            self.embedding.position=Position()
            self.attention=nn.MultiheadAttention(8,2,batch_first=True)
            self.norm=nn.LayerNorm(8)
        def forward(self,ids,need_weights=False):
            x=self.embedding.token(ids)
            x=x+self.embedding.position(x)
            z=x+ids.ne(0).unsqueeze(-1).float()
            return self.norm(x+self.attention(z,z,z,need_weights=False)[0]),None,None
    class Model(nn.Module):
        def __init__(self):
            super().__init__()
            self.bert=nn.Module()
            self.bert.encoder=Encoder()
            self.fitness_head=nn.Linear(8,1)
    torch.manual_seed(42)
    model=Model().eval()
    bare=torch.tensor([3,6,7,8,4,0,0,0,0,0,0,0])
    shifted=torch.cat([bare[:1],bare[-2:],bare[1:-2]])
    with torch.inference_mode():
        direct=model.fitness_head(model.bert.encoder(bare[None,:])[0][:,0]).item()
    baseline=score_with_positions(model,bare,list(range(12)))
    restored=score_with_positions(model,shifted,anchored_ids(12,3,2,0))
    assert baseline==pytest.approx(direct,abs=1e-6)
    assert restored==pytest.approx(baseline,abs=1e-6)
    assert not model.bert.encoder.embedding.position.pembd._forward_pre_hooks
    with pytest.raises(ValueError):
        score_with_positions(model,bare,[0]*12)
