"""Regression checks for the upstream lowercase nucleotide tokenizer."""
import pytest
from ribozyme_cleavage.fitness_model import encode

class LowercaseTokenizer:
    vocab = {"[PAD]":0,"[UNK]":1,"[CLS]":3,"[SEP]":4,"a":6,"c":8,"g":11,"t":19}
    def tokenize(self, sequence):
        return list(sequence.lower())
    def convert_tokens_to_ids(self,tokens):
        return [self.vocab.get(t,1) for t in tokens]

def test_lowercase_tokens():
    pytest.importorskip("torch")
    assert encode(LowercaseTokenizer(),"ACGU",8).tolist()==[3,6,8,11,19,4,0,0]

def test_invalid_sequence():
    pytest.importorskip("torch")
    with pytest.raises(ValueError):
        encode(LowercaseTokenizer(),"ACGN",8)


def test_checkpoint_source_pair():
    from ribozyme_cleavage import fitness_model
    assert fitness_model.UPSTREAM_REV == "7eb076753bbe951ce128c49accb38d370462aaee"
    assert fitness_model.CHECKPOINT_MD5 == "f13a46029a02d37077b5360e6a7dadc6"
