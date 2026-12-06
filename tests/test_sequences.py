from ribozyme_cleavage import data

def test_all_ivt_sequences():
    seq = data.load_construct_sequences()
    assert set(seq.construct) == {"G1", "G2", "G3", "G4", "G5", "G6", "G1h", "G2h"}
    assert len(seq) == 8
    assert seq.sequence.str.fullmatch("[ACGU]+").all()
    assert seq.set_index("construct").loc["G2h", "sequence"].startswith("GAC")
    crosscheck = seq.merge(data.load_plasmid_sequences(), on="construct", suffixes=("_ivt", "_plasmid"))
    assert len(crosscheck) == 4
    assert crosscheck.sequence_ivt.eq(crosscheck.sequence_plasmid).all()
