# Verified DNA duplication with an unresolved protein consequence

ARIANE 1.10.19 assesses exact DNA duplications after verifying the complete
allele against both local GRCh37 and GRCh38 reference maps. The protein
consequence can remain `p.?`. An unverified DNA interval still produces an
error. The change applies to the variant type and contains no variant allowlist.

For `BRCA1 c.5468-10_5521dup`, both assemblies confirm 64 duplicated bases.
The interval spans an intron-exon boundary. The original source reports
`p.Ser1841fs` and laboratory class 4. Retaining all duplicated bases in mature
RNA predicts `p.(Ser1841ThrfsTer10)`; this conditional calculation does not
establish which splice acceptor is used.

Independent checks on 14 December 2026:

- [Mutalyzer](https://mutalyzer.nl/api/normalize/NC_000017.11%28NM_007294.4%29%3Ac.5468-10_5521dup)
  validates the DNA description and reports `ESPLICESITE` for protein and RNA.
- [Ensembl VEP](https://rest.ensembl.org/vep/human/hgvs/BRCA1%3Ac.5468-10_5521dup?canonical=1&hgvs=1&content-type=application%2Fjson)
  reports a splice-region/intronic consequence without a protein HGVS.
- HECTOR reports frameshift from aa 1841, PVS1 Very Strong and PM5_PTC Strong,
  giving Pathogenic with 12 points. Its response contains no complete protein
  HGVS or RNA record.

ARIANE evaluates usable evidence without interpreting the unknown protein
effect as a premature termination. It returns VUS with zero points for this
variant, provides a transcript-review recommendation, and retains the verified
genomic alleles in normalization provenance. PVS1/PTC, PM5_PTC and the earlier
BP4 assignment are not applied. The laboratory class remains unchanged.

The review is labelled as variant context. It does not advertise an RNA assay
result or prefill experimental findings. A documented transcript consequence
or applicable curated RNA assessment can subsequently supply evidence through
the existing review workflow.
