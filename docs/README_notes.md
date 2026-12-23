Design change from day 1 testing: consensus output is NUCLEOTIDE, not amino acid.
`bin/make_consensus.py` in the v0.1.0 scaffold emits protein and must be rewritten
to emit the pol nucleotide sequence (HXB2 2253-5093 frame), substituting the
majority codon per position and, for minority calls above the threshold, emitting
a second record. sierralocal silently returns nothing for protein input.
