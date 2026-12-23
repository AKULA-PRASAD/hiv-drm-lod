# Day 1 checklist

Verify before writing anything new. Each of these can cost a day if wrong.

- [ ] `pip install sierralocal` succeeds; `sierralocal` scores a test pol FASTA
      and prints an HIVdb version. Record the version.
- [ ] HXB2 K03455.1 downloads from GenBank; its length is 9719 bp.
- [ ] The PR/RT/IN coordinates in `bin/hxb2.py` translate to protein sequences
      starting PQITLW (PR), PISPIE (RT), FLDGID (IN). If not, the frame is off.
- [ ] Every `mut_codon` in `assets/drm_panel.tsv` is ONE substitution from the
      HXB2 wild-type codon at that position.
- [ ] `art_illumina` runs and produces paired FASTQ.
- [ ] `docker build .` succeeds and all pinned versions resolve.

Then: one toy sample through ALIGN and CODON_VARIANTS end to end.

Unfinished in the scaffold (marked TODO in the code):
- read-pair shuffling and concatenation in `make_mixtures.py`
- `bin/qc_gates.py` and `bin/plot_lod.py`
- `tests/data/` fixtures
