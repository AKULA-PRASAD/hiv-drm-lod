# Day 1 verification record

Date: 2026-12-23. Every check below was run, not assumed.

## Reference

`assets/hxb2.fasta` was extracted from the `HXB2_x_ConsensusB` reference
sequence bundled inside sierralocal's `data/alignment-config_hiv1.json`, not
downloaded separately. Length 9719 bp, which matches HXB2 (GenBank K03455.1).

Using the reference that ships with the scoring tool removes a whole class of
error: the pipeline and HIVdb cannot disagree about coordinates.

## Gene coordinates

Taken from the same config file (`fragmentConfig` → `refRanges`), 1-based
inclusive on HXB2:

| Gene | Range | Codons | Translation starts | Internal stops |
|---|---|---|---|---|
| PR | 2253–2549 | 99  | PQITLWQR | 0 |
| RT | 2550–4229 | 560 | PISPIETV | 0 |
| IN | 4230–5093 | 288 | FLDGIDKA | 0 |

All three are in frame (nt length divisible by 3) and translate without an
internal stop. **Corrected during this check:** the IN end coordinate was
initially written as 5096; the authoritative value is 5093.

## DRM panel

All 9 wild-type amino acids in `assets/drm_panel.tsv` were confirmed against
HXB2 at the stated codon, and every `mut_codon` is exactly one substitution from
the wild-type codon.

**T215Y was dropped.** HXB2 codon 215 is ACC (Thr); TAC (Tyr) is two
substitutions away. This is why T215Y does not arise directly in patients but
through intermediate revertants such as T215S/C/D. Planting it would have
misrepresented a single mutational step. T215S is reachable in one substitution
(ACC→TCC) if a thymidine-analogue position is wanted later.

## Scoring

`sierralocal` 0.3.0, HIVdb algorithm **9.4** (`data/HIVDB_9.4.xml`).

- **Input must be nucleotide, not amino acid.** A protein FASTA returns empty
  `alignedGeneSequences` with no error. This was found by testing, and is the
  reason `make_consensus.py` must emit a nucleotide consensus.
- Wild-type pol (negative control): zero DRMs, zero non-zero drug scores.
- Mutant pol: all 9 planted DRMs recovered exactly — M46I, V82A, L90M (PR);
  K65R, K103N, Y181C, M184V (RT); Q148H, N155H (IN) — with high-level
  resistance called for NFV, 3TC/FTC, EFV/NVP, RAL/EVG/CAB.

## Open issues

- sierralocal reports a `CA` (capsid) gene block with spurious mutations for the
  mutant pol input, although the input covers 2085–5093 and CA is 1186–1878.
  The wild-type input gives a clean CA block. Until this is understood, the
  pipeline restricts scoring output to PR, RT and IN and ignores other genes.
- Both inputs report `N277X`/`F278X` in RT. Consistent across wild type and
  mutant, so it does not affect DRM calls, but the cause is not yet established.

## APOBEC

`data/apobec_drms.json` contains 18 APOBEC-context DRMs. PR M46I and RT D67N are
on that list; M46I is kept in the panel so the APOBEC QC gate has a real case.

## Day 2 verification

Full toolchain run end to end on a 5-level ladder (2000x, 1 replicate):
ART MiSeq v3 simulation -> minimap2 -> codon table -> QC gates -> nucleotide
consensus -> sierralocal.

- Frame confirmed in the real pipeline output, not only in the reference check:
  PR codon 1 reads `CCT` (P of PQITLW).
- Recovery at 20% planted: PR90M 22.1%, RT184V 18.6%, IN155H 19.4%.
- Threshold behaviour confirmed in a closed-loop test: DRMs planted at 3% are
  reported at a 1% threshold and absent at a 5% threshold.
- Error floor visible in the data: spurious codons appear at about 1/1700
  (0.06%) per position, consistent with the measured false-positive rate of
  1.06 per 1000 codons in the 0% control.
- APOBEC gate fires correctly: PR46I flagged at 23.6% in the mutant mixture
  (it is on the HIVdb APOBEC list and is in the panel for exactly this reason),
  and not flagged in the 0% control.
- Coverage gate: 34/947 codons masked at 2000x with 250 bp reads, from amplicon
  ends. Below the 10% default failure threshold.

### Performance note
The first codon caller refetched the alignment once per codon (947 passes) and
did not finish within 5 minutes. Rewritten to a single pass that builds each
read's reference-to-query map once: 2.5 s for the same sample.

## Container verification

`ghcr.io/akula-prasad/hiv-drm-lod:0.1.0`, built linux/amd64, reports
minimap2 2.31, samtools 1.23.1, ART 2016.06.05 and HIVdb 9.4 — the same
versions the published benchmark was run with.
