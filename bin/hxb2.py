"""HXB2 (GenBank K03455.1) coordinates for the pol regions scored by HIVdb.

VERIFY THESE before trusting any output. They are 1-based, inclusive, on the
HXB2 genome, and are the standard boundaries used by the Stanford HIVdb tools.
Check them against https://www.hiv.lanl.gov/ HXB2 annotation on day 1 and record
the check in docs/PROVENANCE.md. An off-by-one here silently shifts every codon.
"""

# region: (start, end, n_codons) on HXB2 K03455.1
REGIONS = {
    "PR": (2253, 2549, 99),
    "RT": (2550, 4229, 560),
    "IN": (4230, 5093, 288),
}

# HIVdb only scores the first 240 RT codons in routine genotyping.
RT_SCORED_CODONS = 240


def codon_positions(region):
    """Yield (codon_number, genome_start) for every codon in a region."""
    start, end, n = REGIONS[region]
    for i in range(n):
        yield i + 1, start + 3 * i
