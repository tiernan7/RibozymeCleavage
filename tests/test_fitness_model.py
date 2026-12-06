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
