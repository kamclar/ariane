# Kohler et al. 2026

Kohler K, Weyandt JD, Young C et al. Translating high-throughput multiplexed
functional data into clinical classification of BRCA2 variants. Genome Medicine
(2026). https://doi.org/10.1186/s13073-026-01842-4

Retrieved 2026-12-10, accepted manuscript published 2026-12-03.
License: [Creative Commons Attribution 4.0](https://creativecommons.org/licenses/by/4.0/).
Attribution and source links are retained in `metadata.json`.

- `supplementary.xlsx`: unchanged Supplementary Material 2, Table S2.
- `supplementary_methods.docx`: unchanged Supplementary Material 1, including
  Table S1, Figure S1 and protection-edit exclusions.
- `table_s2.csv`: all 981 Table S2 data rows, exported with stable column names
  and original worksheet row numbers. The column map is in `metadata.json`.
- `metadata.json`: source profile, calibration origin, validation counts,
  limitations and original resource hashes/URLs.
- `table_profile.json`: Excel reader profile with worksheet, row range and
  named column positions. The shared reader also supports CSV and TSV profiles.

Rebuild the JSON and CSV from the pinned original files:

```bash
python scripts/build_kohler2026_source.py data/phase2/kohler2026 data/phase2/kohler2026
```

Run the builder in ARIANE's environment with the pinned Phase 2 library installed.
`--table-profile` can select an alternative table layout. The builder checks the
pinned original files and the expected Table S2 rows before writing the export.

Repeated rows and source inconsistencies remain in this export. The importer
records mapping and interpretation separately. All source clinical classes and
points retain their publication-specific meanings. See
[the catalogue documentation](../../../docs/phase2_catalogue_pilot.md#kohler-2026-publication-source)
for mapping counts and review behavior.
