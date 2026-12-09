# Phase 2 catalogue pilot

The first catalogue path covers Hu et al. 2024, MaveDB
`urn:mavedb:00001224-a-1` (PMID 38417439). The downloaded target sequence matches
the full CDS of ARIANE's pinned BRCA2 transcript `NM_000059.4`. All 462 source
DNA descriptions and their reported protein consequences agree with the local
HGVS engine and protein reference `NP_000050.3`.

## Runtime and import

Run these commands from the ARIANE repository with its environment active:

```bash
python -m pip install -e '../ariane-literature[postgres]'
export ARIANE_PHASE2_DATABASE_URL='postgresql://USER:PASSWORD@127.0.0.1:55432/phase2_pilot'
export ARIANE_PHASE2_SNAPSHOT_DIR='/absolute/path/to/catalogue_snapshots'
python -m scripts.phase2_catalogue migrate
python -m scripts.phase2_catalogue import /path/to/metadata.json /path/to/scores.csv
```

The connection and snapshot directory must also be set for the ARIANE web
process. No catalogue connection is opened at application import. Without the
connection setting, the catalogue panel is hidden. An unavailable or incompatible
catalogue is reported separately from a successful search with no matching data.

The migration command owns DDL. Import commands need source-file write access
and database permissions for import rows and active-batch status. The web process
needs source-file read access, table reads and inserts into `prefill_snapshots`
and `usage_references`. Use separate maintenance and web credentials in deployment.

## Stored data and library boundary

`litevidence` owns SQL and migration 001. Raw metadata and score files are kept
in a content-addressed snapshot directory. PostgreSQL holds source references,
immutable import batches, measurements, mappings, calibrations, prefill snapshots
and usage references. The assay description is retained in the batch manifest.
Measurements and mappings belong to an import batch; calibration alternatives
retain their identifiers, content hashes, RUO status and replacement links.

The importer compares the source CDS with the supplied reference and calls the
existing ARIANE HGVS engine. Missing DNA, a different reference sequence or a
normalization failure remains unmapped with a reason. Conflicting protein
annotations remain ambiguous. No protein-to-DNA conversion is inferred by position.

Candidates are assembled at query time through the library interface. The pilot
prepares one candidate per snapshot. Selection uses the same normalized DNA
identity, transcript and CDS hash as ARIANE. Prefill preparation checks the query
baseline, source-file hashes and input versions. Changes require a fresh selection.
Previous snapshots remain readable. The first pilot does not yet compose evidence
across studies or import protein-only/RNA datasets into this catalogue.

## Review forms and audit

The panel shows the assay, score, publication and reported calibrations. Choosing
a calibration and copying its data opens the existing PS3 or BS3 review workflow.
The criterion remains disabled, the strength is blank and calibration review
fields are reset. The original source strengths, including Moderate and RUO
results, stay visible alongside ARIANE's existing VCEP strength options.

The manual evidence record stores the complete original prefill envelope and the
user's calibration choice separately. Its source hash, variant and calibration
identifier are checked before manual evaluation. The review and a pending usage
event are saved in one SQLite transaction. PostgreSQL receives only a reference
to that review and prefill; clinical decisions remain in ARIANE.

Copied source data remains in the audit when its criterion is left disabled.
The saved enabled flag records whether that criterion was selected for evaluation.

Undelivered references can be retried with:

```bash
python -m scripts.phase2_catalogue deliver-uses
```

Saving and reading the local review does not depend on successful delivery of that
reference. Delivery is idempotent. Saved source values are included in audit JSON.

## Checks

The pilot checks all 462 mappings, range endpoints and calibration alternatives,
schema compatibility, repeat imports, database rollback, stale selections,
withdrawal, new data after an empty search, source corruption and prefill
immutability. Browser behavior tests cover explicit calibration choice, disabled
criteria, blank strength and responses belonging to a previous variant.

PostgreSQL integration tests require `LITEVIDENCE_TEST_DSN` pointing to a local
development server with permission to create temporary test databases. Each test
database has a generated name and is removed after the test. The pilot database
is retained.
