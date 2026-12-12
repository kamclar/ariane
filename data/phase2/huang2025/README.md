# Huang 2025 BRCA2 functional evidence

Huang H, Hu C, Na J et al. Functional evaluation and clinical classification of
BRCA2 variants. Nature (2025). DOI: 10.1038/s41586-024-08388-8. PMID: 39779857.

The original supplementary workbook and article XML are retained unchanged.
`table_profile.json` defines the columns read by the shared table reader.
`table_s3_s8.csv` joins the functional results in Table S3 with the exact allele
and published MAVE PS3/BS3 columns in Table S8. It contains 6,959 unique alleles.
Both original worksheet row numbers are retained. The local HGVS provider
verified all 6,959 cDNA and GRCh38 descriptions and their protein consequences.

The model score, confidence interval and posterior probability come from
Table S3. The raw fold-change score comes from Table S8. They remain separate
fields. Reported Strong proposals require agreement between the functional
category and the explicit MAVE PS3/BS3 points in Table S8. Protection-edit
codons and the total exon 26 interval require additional applicability review.

The catalogue prepares PS3/BS3 forms with the source measurement, calibration
origin and source locations. Criteria remain disabled and curated strengths
blank until the user completes the review. The publication's other criteria,
total points and final classification are source context. ARIANE computes its
working classification using the current ENIGMA policy.

For BRCA2 c.7988A>G, the publication model score is -0.940087546241457 and the
raw score is -1.51324544792569. Table S8 reports PS3 Strong. With acceptance of
that functional evidence, current PM2 Supporting and PP3 Supporting produce
six points and Likely Pathogenic. The publication's v1.1 total is seven points.

The Huang experiment also occurs in MaveDB and the Kohler reanalysis. Its DOI
is retained as the experimental identifier. Review overlapping observations
before combining evidence.

Rebuild from the original files:

```bash
python -m scripts.build_huang2025_source \
  data/phase2/huang2025/supplementary.xlsx \
  data/phase2/huang2025/article.xml \
  data/phase2/huang2025
```
