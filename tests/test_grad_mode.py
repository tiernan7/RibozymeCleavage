import pytest
torch = pytest.importorskip("torch")
from ribozyme_cleavage import models, training


def test_training_under_disabled_grad():
    head = models.LinearCleavageHead(3)
    loader = training.make_dataloader(torch.ones(4, 3), torch.zeros(4))
    optimizer = torch.optim.SGD(head.parameters(), lr=0.1)
    before = head.linear.weight.detach().clone()
    with torch.no_grad():
        training.fit(head, loader, optimizer, torch.nn.MSELoss(), epochs=2)
        assert not torch.is_grad_enabled()
    assert not torch.equal(before, head.linear.weight)


def test_loader_restores_grad_mode(monkeypatch):
    pytest.importorskip("mrna_bench")
    from ribozyme_cleavage import representations
    def upstream(*args, **kwargs):
        torch.set_grad_enabled(False)
        return object()
    monkeypatch.setattr(representations.mb, "load_model", upstream)
    with torch.enable_grad():
        representations.load_model("RNA-FM", "rna-fm")
        assert torch.is_grad_enabled()
