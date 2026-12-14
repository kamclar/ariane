# Protein prediction for exact DNA duplications

ARIANE 1.10.20 derives the protein consequence of an exact duplication that
crosses an intron-exon boundary when the extra copy can be represented as an
insertion inside the coding exon. The complete sequence and equivalent
insertion must produce identical DNA alleles in both GRCh37 and GRCh38.

The original `dup` notation remains the variant identifier. The equivalent
insertion and both verified genomic alleles are recorded in normalization
provenance. The existing reference-transcript engine computes the protein
prediction. Experimental RNA is not an input to this conversion.

For `BRCA1 c.5468-10_5521dup`, the 64-base copy is inserted after c.5521.
The predicted protein is `p.(Ser1841ThrfsTer10)`, with termination at 1850.
Existing Table 4 rules assign PVS1 Very Strong (+8) and PM5_PTC Strong (+4),
giving Pathogenic, class 5. The supplied laboratory class remains LP, class 4.

The 65-base control `c.5468-11_5521dup` predicts termination at 1855 and
receives neither PVS1 nor PM5_PTC under the existing last-exon boundary rule.
The 63-base control is in-frame. Positive-strand BRCA2 and negative-strand
BRCA1 inputs are covered by regression tests.

Duplications ending in an intron retain an unknown protein consequence.
Intervals without complete reference coverage are not converted. Incorrect
explicit sequences and incompatible supplied protein descriptions are rejected.

Version 1.10.19 returned `p.?` and VUS for the example above. Its intronic-offset
shortcut prevented a valid sequence-derived conversion. The 1.10.20 correction
changes normalization; criterion strengths and classification rules are unchanged.
