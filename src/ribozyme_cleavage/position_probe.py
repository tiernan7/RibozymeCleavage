"""Nonstandard positional-ID interventions for frozen NucleicBERT.

Keep every position ID exactly once, including padding positions. No weights
or attention masks are changed. These are computational probes, not a new
validated predictor.
"""
import math


def anchored_ids(total, domain, left, right):
    """Physical layout CLS | left | domain | right | SEP | trailing PAD.

    Anchor CLS/domain/SEP to the bare-domain IDs 0, 1..domain, domain+1.
    Flanks use IDs from the bare-domain padding region, left then right.
    With a PAD-only left flank and right=0, this exactly permutes the
    bare-domain (token, position-ID) pairs, preserving the CLS readout.
    """
    if domain < 1 or min(left, right) < 0 or domain+left+right+2 > total:
        raise ValueError("Invalid domain/flank lengths")
    first = domain+2
    return ([0] + list(range(first,first+left)) + list(range(1,domain+1))
            + list(range(first+left,first+left+right)) + [domain+1]
            + list(range(first+left+right,total)))


def score_with_positions(model, input_ids, position_ids):
    """Run upstream inference with only the learned position lookup overridden."""
    import torch
    if model.training:
        raise ValueError("Expected a model in evaluation mode")
    device = next(model.parameters()).device
    ids = torch.as_tensor(input_ids,dtype=torch.long,device=device)
    pos = torch.as_tensor(position_ids,dtype=torch.long,device=device)
    if ids.ndim != 1 or ids.shape != pos.shape or not torch.equal(
        pos.sort().values,torch.arange(ids.numel(),device=device)
    ):
        raise ValueError("Position IDs must be a permutation of the original token positions")
    if pos[0].item()!=0:
        raise ValueError("CLS must remain at position zero")
    encoder = model.bert.encoder
    lookup = encoder.embedding.position.pembd
    calls = 0
    def override(module,args):
        nonlocal calls
        calls += 1
        if len(args)!=1 or args[0].shape!=(1,ids.numel()):
            raise RuntimeError("Unexpected upstream position lookup")
        return (pos.unsqueeze(0),)
    hook = lookup.register_forward_pre_hook(override)
    try:
        with torch.inference_mode():
            hidden,_,_ = encoder(ids.unsqueeze(0),need_weights=False)
            score = model.fitness_head(hidden[:,0]).item()
    finally:
        hook.remove()
    if calls!=1 or not math.isfinite(score):
        raise RuntimeError("Position override did not execute exactly once or produced a nonfinite score")
    return score
