# UCSC clinical LR source correction, 14 December 2026

ARIANE 1.10.18 uses the UCSC ENIGMA release of 5 November 2026. ENIGMA VCEP specifications remain v1.2.

## Source correction

UCSC excludes Zanti 2025 ccLR labelled No evidence* from the publisher-combined LR following ENIGMA VCEP guidance. Values and exclusion reasons are retained. ccLR-only excluded records have no combined LR or criterion. Excluded observations do not support the contribution-count requirement for BP5 Strong.

The release also merges equivalent source alleles and changes numeric display to five significant figures. ARIANE preserves prior source notations as aliases after reference validation, using no historical LR values.

## Verified source impact

| Measure | Previous source | November source |
| --- | ---: | ---: |
| Reference-validated alleles | 12950 | 12947 |
| Raw source rows | 13481 | 13182 |
| Numeric combined LR records | 12656 | 5863 |
| ccLR-only excluded records | 0 | 7084 |
| Unresolved normalized-source conflicts | 294 | 0 |

Shared alleles crossing a PP4/BP5 criterion or strength boundary: 4176. Evidence-direction changes (including informative to neutral): 3973.
Added normalized keys: 32; removed keys: 35; modified records: 10842.

All 8261 mapped No evidence* ccLR values are explicitly excluded. For rows with other evidence, the published combined LR is checked against the remaining component product within the precision of the published values. No runtime source components are multiplied again.

## Validation

- Regression cases cover excluded ccLR alone, excluded ccLR with other evidence in either direction, informative ccLR, excluded zero, invalid source combinations and explicit release dates.
- Snapshot tests cover all excluded records, merged alleles, retained HGVS aliases, counts and checksums.
- The new state no_informative_evidence is present in the API contract and has a readable browser label. Original values and exclusion reasons are displayed in clinical LR details.
- The candidate workflow accepts a release date verified from the publisher build record when dataVersion is descriptive.

## Sources

- [UCSC Methods and Changelog](https://hgdownload.soe.ucsc.edu/hubs/enigma/enigma.html).
- [UCSC build record, release 2026-11-05](https://github.com/ucscGenomeBrowser/kent/blob/master/src/hg/makeDb/doc/enigma.txt).
- BigBed SHA-256: `833ca06d1dce0a0e412ee2e7fc3f345caf4037760caa310923cf58d2bb63182c`.
- Converted BED SHA-256: `d4f24f3b40669be68e8d6cfbbf406d03a6d889555ccf0e7a57424607d47e9672`.
- UCSC converter SHA-256: `31305f8abc4c84934703c866eb8bbabd6012f192522fbf8ad2aef0191451f2bc`.

## Added and removed normalized keys

### Added

- `BRCA1:c.-19-22_-19-21dup`
- `BRCA1:c.-19-55dup`
- `BRCA1:c.-20+107dup`
- `BRCA1:c.135-103dup`
- `BRCA1:c.301+2dup`
- `BRCA1:c.301+89_301+91dup`
- `BRCA1:c.302-41dup`
- `BRCA1:c.4185+21_4185+22dup`
- `BRCA1:c.4186-2197dup`
- `BRCA1:c.4186-2416dup`
- `BRCA1:c.4186-2981dup`
- `BRCA1:c.4357+1dup`
- `BRCA1:c.4357+75dup`
- `BRCA1:c.4358-2719dup`
- `BRCA1:c.4358-49dup`
- `BRCA1:c.4358-75dup`
- `BRCA1:c.441+2_441+6dup`
- `BRCA1:c.441+30_441+38dup`
- `BRCA1:c.441+33_441+38dup`
- `BRCA1:c.441+6dup`
- `BRCA1:c.442-62dup`
- `BRCA1:c.4484+99dup`
- `BRCA1:c.4675+92_4675+93dup`
- `BRCA1:c.4987-1422_4987-1421dup`
- `BRCA1:c.5333-51dup`
- `BRCA1:c.5407-69dup`
- `BRCA1:c.5467+21dup`
- `BRCA1:c.5468-102_5468-101dup`
- `BRCA1:c.548-18dup`
- `BRCA1:c.671-49dup`
- `BRCA1:c.75_80dup`
- `BRCA1:c.81-3912dup`

### Removed

- `BRCA1:c.-19-21_-19-20insAT`
- `BRCA1:c.-19-55_-19-54insC`
- `BRCA1:c.-20+107_-20+108insG`
- `BRCA1:c.135-103_135-102insA`
- `BRCA1:c.301+2_301+3insT`
- `BRCA1:c.301+91_301+92insTAA`
- `BRCA1:c.302-41_302-40insT`
- `BRCA1:c.4185+22_4185+23insTG`
- `BRCA1:c.4186-2197_4186-2196insA`
- `BRCA1:c.4186-2416_4186-2415insA`
- `BRCA1:c.4186-2981_4186-2980insT`
- `BRCA1:c.4357+1_4357+2insG`
- `BRCA1:c.4357+75_4357+76insA`
- `BRCA1:c.4358-2719_4358-2718insG`
- `BRCA1:c.4358-49_4358-48insT`
- `BRCA1:c.4358-75_4358-74insA`
- `BRCA1:c.441+38_441+39insCTTCTT`
- `BRCA1:c.441+38_441+39insCTTCTTCTT`
- `BRCA1:c.441+6_441+7insA`
- `BRCA1:c.441+6_441+7insTAAAA`
- `BRCA1:c.442-62_442-61insT`
- `BRCA1:c.4484+2_4484+3insGGAAAGGT`
- `BRCA1:c.4484+99_4484+100insT`
- `BRCA1:c.4675+93_4675+94insCT`
- `BRCA1:c.4987-1421_4987-1420insGG`
- `BRCA1:c.5333-51_5333-50insG`
- `BRCA1:c.5407-69_5407-68insA`
- `BRCA1:c.5467+21_5467+22insT`
- `BRCA1:c.5468-101_5468-100insAT`
- `BRCA1:c.548-18_548-17insT`
- `BRCA1:c.671-49_671-48insT`
- `BRCA1:c.71_81del`
- `BRCA1:c.80_80+1insCATCTG`
- `BRCA1:c.81-12_81-11insC`
- `BRCA1:c.81-3912_81-3911insA`
