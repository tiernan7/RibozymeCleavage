"""Native RNA-FM attention and masked-language-model readouts.

These are frozen model outputs, not cleavage predictors or contact probabilities.
All positions accepted by this module are zero-based nucleotide indices.
"""
import numpy as np
import pandas as pd
import torch

BASES = "ACGU"


def _tokens(encoder, sequence):
    sequence = sequence.upper().replace("T", "U")
    if not sequence or set(sequence) - set(BASES):
        raise ValueError("Expected an unambiguous RNA sequence")
    converter = encoder.batch_converter
    alphabet = converter.alphabet
    if alphabet.k_mer != 1:
        raise ValueError("Expected single-nucleotide tokenizer")
    start = int(alphabet.prepend_bos)
    _, _, tokens = converter([("", sequence)])
    if tokens.shape != (1, len(sequence)+start+int(alphabet.append_eos)):
        raise ValueError("Unexpected token shape")
    if tokens.shape[1] > encoder.max_length:
        raise ValueError("Sequence exceeds context length")
    expected = torch.tensor([alphabet.get_idx(base) for base in sequence])
    if not torch.equal(tokens[0,start:start+len(sequence)].cpu(), expected):
        raise ValueError("Token alignment failed")
    return sequence, tokens.to(encoder.device), alphabet, start


@torch.no_grad()
def nucleotide_attention(encoder, sequence, layers=(4,8,12)):
    """Return raw nucleotide-to-nucleotide attention, heads x L x L by layer.

    Remove special-token rows/columns without renormalization. The missing
    mass is attention to special tokens. Layer indices are one-based.
    """
    sequence, tokens, _, start = _tokens(encoder, sequence)
    encoder.model.eval()
    output = encoder.model(tokens, need_head_weights=True)
    a = output["attentions"]
    if a.ndim != 5 or a.shape[0] != 1 or a.shape[-2:] != (tokens.shape[1],)*2:
        raise ValueError(f"Unexpected attention shape {tuple(a.shape)}")
    if not layers or any(layer < 1 or layer > a.shape[1] for layer in layers):
        raise ValueError("Layer out of range")
    stop = start+len(sequence)
    result = {}
    for layer in layers:
        values = a[0,layer-1,:,start:stop,start:stop].detach().float().cpu().numpy().copy()
        if not np.isfinite(values).all() or np.min(values) < -1e-6:
            raise ValueError("Invalid attention weights")
        result[layer] = values
    return result


@torch.no_grad()
def masked_log_probs(encoder, sequence, positions, batch_size=8):
    """One mask per input; return full-vocabulary log probabilities for A,C,G,U.

    Each row is conditioned on the original sequence at all other positions.
    Do not renormalize over the four bases or exponentiate a sum as a joint
    sequence probability. Positions are zero-based.
    """
    sequence, tokens, alphabet, start = _tokens(encoder, sequence)
    positions = list(positions)
    if not positions or len(set(positions)) != len(positions) or any(
        not isinstance(i, (int,np.integer)) or i < 0 or i >= len(sequence) for i in positions
    ) or batch_size < 1:
        raise ValueError("Invalid positions or batch size")
    base_ids = [alphabet.get_idx(base) for base in BASES]
    if len(set(base_ids)) != 4 or alphabet.unk_idx in base_ids:
        raise ValueError("Tokenizer does not distinguish the four RNA bases")
    encoder.model.eval()
    rows = []
    for offset in range(0,len(positions),batch_size):
        ix = torch.tensor(positions[offset:offset+batch_size], device=tokens.device) + start
        batch = tokens.repeat(len(ix),1)
        row = torch.arange(len(ix),device=tokens.device)
        batch[row,ix] = alphabet.mask_idx
        logits = encoder.model(batch)["logits"]
        if logits.ndim != 3 or logits.shape[:2] != batch.shape:
            raise ValueError("Unexpected masked-LM logits shape")
        lp = logits[row,ix].float().log_softmax(dim=-1)[:,base_ids]
        rows.append(lp.cpu().numpy())
    values = np.concatenate(rows)
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite masked log probabilities")
    frame = pd.DataFrame(values, columns=list(BASES))
    frame.insert(0,"base",[sequence[i] for i in positions])
    frame.insert(0,"position",np.array(positions)+1)
    frame["observed_logp"] = values[np.arange(len(positions)),[BASES.index(sequence[i]) for i in positions]]
    return frame


def mutation_preferences(encoder, seq_a, seq_b, batch_size=8):
    """Compare both alleles in both sequence backgrounds, one masked site at a time."""
    if len(seq_a) != len(seq_b):
        raise ValueError("Equal-length position-matched sequences required")
    positions = [i for i,(a,b) in enumerate(zip(seq_a,seq_b)) if a != b]
    if not positions:
        raise ValueError("No substitutions")
    rows = []
    for background, seq in (("A",seq_a),("B",seq_b)):
        logp = masked_log_probs(encoder,seq,positions,batch_size)
        for (_,row),i in zip(logp.iterrows(),positions):
            rows.append({"background":background,"position":i+1,
                         "allele_A":seq_a[i],"allele_B":seq_b[i],
                         "logp_A":row[seq_a[i]],"logp_B":row[seq_b[i]],
                         "log_odds_B_vs_A":row[seq_b[i]]-row[seq_a[i]]})
    return pd.DataFrame(rows)
