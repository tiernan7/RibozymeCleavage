import numpy as np
import torch
from types import SimpleNamespace
from ribozyme_cleavage import native_outputs as n


class Alphabet:
    k_mer=1
    prepend_bos=True
    append_eos=True
    unk_idx=7
    mask_idx=6
    def get_idx(self,base):
        return "ACGU".index(base)+1


class Converter:
    alphabet=Alphabet()
    def __call__(self, batch):
        s=batch[0][1]
        return None,None,torch.tensor([[0]+[self.alphabet.get_idx(x) for x in s]+[5]])


class Model:
    def eval(self):
        return self
    def __call__(self,tokens,need_head_weights=False):
        b,l=tokens.shape
        if need_head_weights:
            a=torch.ones(b,12,2,l,l)/l
            return {"attentions":a}
        assert torch.all((tokens==6).sum(1)==1)
        logits=torch.arange(8,dtype=torch.float32).expand(b,l,8).clone()
        return {"logits":logits}


def encoder():
    return SimpleNamespace(batch_converter=Converter(),model=Model(),max_length=1024,device="cpu")


def test_attention_crop():
    a=n.nucleotide_attention(encoder(),"ACGU")
    assert a[4].shape==(2,4,4)
    np.testing.assert_allclose(a[4].sum(-1),4/6)


def test_masked_probabilities_and_positions():
    p=n.masked_log_probs(encoder(),"ACGU",[3,0,2],batch_size=2)
    assert p.position.tolist()==[4,1,3]
    expected=torch.arange(8,dtype=torch.float32).log_softmax(0).numpy()
    np.testing.assert_allclose(p.observed_logp,expected[[4,1,3]])
    np.testing.assert_allclose(p[list(n.BASES)].to_numpy(),np.tile(expected[1:5],(3,1)))


def test_mutation_preferences():
    p=n.mutation_preferences(encoder(),"ACGU","AGGU")
    assert p.position.tolist()==[2,2]
    np.testing.assert_allclose(p.log_odds_B_vs_A,1.)
