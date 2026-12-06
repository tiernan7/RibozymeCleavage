"""Frozen NucleicBERT CPEB3 fitness inference, matching upstream fitness preprocessing.

Source: KIT-MBS/NucleicBERT, commit 7eb076753bbe951ce128c49accb38d370462aaee.
Checkpoint: Zenodo 16989562 (v1), fitness.ckpt. Keep the September 2025
source paired with these weights; the December 2026 encoder changes attention.
No fitting or fallback random weights.
"""
from pathlib import Path
import sys
import hashlib
import numpy as np

UPSTREAM_REV = "7eb076753bbe951ce128c49accb38d370462aaee"
CHECKPOINT_MD5 = "f13a46029a02d37077b5360e6a7dadc6"
CHECKPOINT_URL = "https://zenodo.org/records/16989562/files/fitness.ckpt?download=1"
CONFIG = dict(vocab_size=25, hidden_size=1024, num_attention_heads=32,
              num_hidden_layers=32, dropout=0.1, max_length=1024,
              position_embedding="learned")


def check_checkpoint(path):
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"{path} missing; run scripts/setup_fitness.py")
    md5 = hashlib.md5()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(8*1024*1024), b""):
            md5.update(chunk)
    if md5.hexdigest() != CHECKPOINT_MD5:
        raise ValueError("Checkpoint checksum differs from the official Zenodo file")
    return path


def encode(tokenizer, sequence, max_length=1024):
    """Mirror FitnessDataset.preprocess; never silently truncate inputs."""
    import torch
    seq = sequence.upper().replace("U", "T")
    if not seq or set(seq)-set("ACGT") or len(seq)>max_length-2:
        raise ValueError("Expected unambiguous sequence within context limit")
    tokens = tokenizer.tokenize(seq)
    if [token.upper() for token in tokens] != list(seq):
        raise ValueError(f"Unexpected tokenizer segmentation: {tokens[:10]}")
    ids = tokenizer.convert_tokens_to_ids(tokens)
    if any(i is None or i in (0, tokenizer.vocab["[UNK]"]) for i in ids):
        raise ValueError("Unexpected unknown/pad nucleotide token")
    ids = [tokenizer.vocab["[CLS]"], *ids, tokenizer.vocab["[SEP]"]]
    return torch.tensor(ids+[0]*(max_length-len(ids)), dtype=torch.long)


def load_fitness(source, checkpoint, device="cpu"):
    import torch
    from transformers import PreTrainedTokenizerFast
    import subprocess
    import types
    source = Path(source).resolve()
    rev = subprocess.check_output(["git","-C",str(source),"rev-parse","HEAD"],text=True).strip()
    if rev != UPSTREAM_REV:
        raise ValueError(f"Expected upstream source {UPSTREAM_REV}, got {rev}; run scripts/setup_fitness.py and restart the kernel")
    # Detect local edits to the model, tokenizer, and inference definitions.
    relevant = ["nucleicbert/models/bert.py",
                "nucleicbert/downstream/fitnessmodule.py",
                "nucleicbert/tokenizers/noncoding_seqs.json"]
    for relative in relevant:
        expected = subprocess.check_output(["git","-C",str(source),"show",f"{UPSTREAM_REV}:{relative}"])
        if (source/relative).read_bytes() != expected:
            raise ValueError(f"Upstream source differs from pinned release: {relative}")
    checkpoint = check_checkpoint(checkpoint)
    sys.path.insert(0,str(source))
    from nucleicbert.models import bert as bert_module
    from nucleicbert.downstream import fitnessmodule as fitness_module
    for module, relative in ((bert_module,relevant[0]),(fitness_module,relevant[1])):
        if Path(module.__file__).resolve() != (source/relative).resolve():
            raise RuntimeError("NucleicBERT was imported from a different checkout; restart the kernel")
    # A checkout can change on disk while the previous encoder remains in memory.
    # Compare the live method with the compiled pinned source (no source execution).
    bert_path = source/relevant[0]
    compiled = compile(bert_path.read_bytes(),str(bert_path),"exec")
    block_code = next(c for c in compiled.co_consts
                      if isinstance(c,types.CodeType) and c.co_name=="TransformerBlock")
    expected_method = next(c for c in block_code.co_consts
                           if isinstance(c,types.CodeType) and c.co_name=="attention_forward")
    actual_method = bert_module.TransformerBlock.attention_forward.__code__
    if (actual_method.co_code, actual_method.co_names, actual_method.co_consts) != (
        expected_method.co_code, expected_method.co_names, expected_method.co_consts):
        raise RuntimeError("Stale NucleicBERT encoder in memory; restart the kernel")
    BERT = bert_module.BERT
    BERTWithFitnessPredictor = fitness_module.BERTWithFitnessPredictor
    tokenizer = PreTrainedTokenizerFast(tokenizer_file=str(source/"nucleicbert/tokenizers/noncoding_seqs.json"))
    # Load only safe tensor/primitive checkpoint data, mapped to CPU.
    payload = torch.load(checkpoint, map_location="cpu", weights_only=True, mmap=True)
    state = payload.get("state_dict", payload)
    if not isinstance(state, dict):
        raise ValueError("Expected a Lightning state_dict or raw state dictionary")
    # Lightning wrapper registers the backbone twice (bert and model.bert).
    # Keep the complete trained model namespace, including its fitness head.
    if any(k.startswith("model.fitness_head.") for k in state):
        state = {k[len("model."):]:v for k,v in state.items() if k.startswith("model.")}
    model = BERTWithFitnessPredictor(BERT(**CONFIG), CONFIG["hidden_size"])
    model.load_state_dict(state, strict=True)
    del state, payload
    model.requires_grad_(False).eval().to(device)
    return model, tokenizer


def predict(model, tokenizer, sequences):
    """One sequence at a time, preserving training padding and trained CLS head.

    The upstream forward requests attention matrices it never uses. Skip their
    materialization but keep the same encoder, CLS pooling and head.
    """
    import torch
    device = next(model.parameters()).device
    scores = []
    with torch.inference_mode():
        for sequence in sequences:
            ids = encode(tokenizer,sequence).unsqueeze(0).to(device)
            hidden, _, _ = model.bert.encoder(ids, need_weights=False)
            value = model.fitness_head(hidden[:,0]).item()
            if not np.isfinite(value):
                raise ValueError("Nonfinite fitness prediction")
            scores.append(value)
    return np.asarray(scores)
