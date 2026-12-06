"""Offline contract test; does not download pretrained weights."""
import pytest

torch = pytest.importorskip("torch")
pytest.importorskip("mrna_bench")
from ribozyme_cleavage import representations


class DummyEncoder:
    def embed_sequence(self, sequence, agg_fn):
        assert "T" not in sequence
        assert agg_fn is torch.mean
        return torch.full((1, 640), float(len(sequence)))


def test_rnafm_embedding_contract():
    x = representations.embed_rnafm_sequences(DummyEncoder(), ["ACGT", "GGU"])
    assert x.shape == (2, 640)
    assert x[:, 0].tolist() == [4., 3.]
    assert not x.is_inference()
    head = torch.nn.Linear(640, 1)
    head(x).sum().backward()
    assert head.weight.grad is not None


def test_invalid_sequence():
    with pytest.raises(ValueError):
        representations.embed_rnafm_sequences(DummyEncoder(), ["ACGN"])
