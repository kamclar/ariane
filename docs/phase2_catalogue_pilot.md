# Phase 2 catalogue pilot

See [Phase 2 architecture](phase2_architecture.md) for the processing paths,
library boundary and review storage.

The first catalogue path covers Hu et al. 2024, MaveDB
`urn:mavedb:00001224-a-1` (PMID 38417439). The downloaded target sequence matches
the full CDS of ARIANE's pinned BRCA2 transcript `NM_000059.4`. All 462 source
DNA descriptions and their reported protein consequences agree with the local
HGVS engine and protein reference `NP_000050.3`.

## Runtime and import

### Server deployment through GitHub

The server installs both repositories from GitHub. `data/phase2/release.json`
pins the `ariane-literature` commit, PostgreSQL image and original Hu 2024 files.
The source files retain their original bytes in Git. Catalogue access uses a
read-only deploy key for the private library repository; its private key stays
on the server. GitHub host keys are verified against GitHub's published keys.

After the ARIANE change has passed GitHub checks, run on the server:

```bash
cd /home/ubuntu/ariane &&
git pull --ff-only origin main &&
sudo venv/bin/python scripts/server-ops/install-phase2-catalogue.py
```

The installer requires the existing Python 3.12 environment, Docker and read-only
library access configured at `/home/ubuntu/.ssh/ariane-literature-deploy` and
`/home/ubuntu/.ssh/ariane-literature-known-hosts`. It installs the pinned library
into ARIANE's environment while preserving its runtime dependency constraints.
It starts PostgreSQL on `127.0.0.1:55432`, imports the source files and checks all
462 mappings, the example score, all seven calibration alternatives and disabled
prefill criteria before restarting ARIANE. A failed health check restores the
previous Phase 2 systemd setting.

Maintenance credentials are root-only in `/etc/ariane/phase2-postgres.env`.
The separate web role can read catalogue tables and insert prefill snapshots.
`/etc/ariane/phase2-web.env` is readable by root and the service
group. The service reads it through `ariane.service.d/phase2.conf`; existing
application secrets remain in their current environment file. Raw snapshots are
read-only inside the web service at `/var/lib/ariane/phase2-snapshots`.

`scripts/server-ops/backup-ariane.sh` includes the catalogue dump and raw snapshots
after the SQLite backups. Existing prefills are immutable. Restore the catalogue with
`pg_restore` into an empty database using the same pinned PostgreSQL image, then
restore the snapshot directory and ARIANE's review database from the same backup
run. Reapply the installer to restore web-role permissions. Credentials are kept
in the server's protected configuration and require a separate protected backup.

To disable the catalogue while retaining its data, remove the Phase 2 service
drop-in and restart ARIANE:

```bash
sudo rm /etc/systemd/system/ariane.service.d/phase2.conf &&
sudo systemctl daemon-reload &&
sudo systemctl restart ariane
```

### Local development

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
needs source-file read access, table reads and inserts into `prefill_snapshots`.
Use separate maintenance and web credentials in deployment.

## Stored data and library boundary

`litevidence` owns SQL and migration 001. Raw metadata and score files are kept
in a content-addressed snapshot directory. PostgreSQL holds source references,
immutable import batches, measurements, mappings, calibrations and prefill
snapshots. The assay description is retained in the batch manifest.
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

The link below the main classification opens a compact review with a proposed
criterion, reported functional result, calibration and assay type.
The publication citation, PMID and DOI links, and data-source dataset identifier
are visible in this summary without opening study details.
Hu 2024 assay defaults come from the source profile in `data/phase2/release.json` and are attached
only when both the dataset identifier and metadata checksum match. The profile
describes the full-length BRCA2 cDNA HDR assay and supplies a protein-only scope
proposal. Missing scope information remains for the reviewer to provide.

A proposal uses the single public primary calibration in the imported MaveDB
data. It must be explicitly non-RUO, have no recorded replacement, include method,
threshold and evidence references, and match one score range. The mapping must be
exact and the PS3/abnormal or BS3/normal conclusion and strength must be supported
by the existing ENIGMA form. This preselection prepares the review; it does not
confirm the assay, controls or strength under ENIGMA.

The reviewer provides an identity and confirms assay applicability and calibration
with pathogenic/benign controls. Clicking Apply prepares the immutable source
snapshot, fills the existing manual criterion and runs the existing status and
evaluation endpoints. A failed eligibility check leaves the criterion disabled.
Removing a confirmation disables its criterion, clears review confirmations and
invalidates the working result. Responses for a previous variant are discarded.

Study methods, original scores and all calibration alternatives are in a collapsed
details section. Other criteria and the full manual-entry forms remain available
below. Changing the calibration or assay scope requires new confirmation.

The original response JSON is retained with the parsed source snapshot. This
preserves numeric serialization such as `4.0` across a browser round trip. The
backend checks the original content hash and agreement with the parsed snapshot,
then restores the original values for the audit record.

Catalogue, RNA, Fanconi and other curated prefills enter the browser form through
`prefillManualCriterion`. Each source adapter supplies the criterion code,
evidence fields, notes and references. The common method copies nested values,
merges references, disables the criterion and invalidates the previous working
result and any in-flight evaluation. Explicit user confirmation enables evidence.
Source-specific mapping, calibration and eligibility checks remain separate.

The manual evidence record stores the complete original prefill envelope and the
user's calibration choice separately. Its source hash, variant and calibration
identifier are checked before manual evaluation. The review is saved in one
SQLite transaction and retains its own source snapshot. Saving, approving and
reading that record requires no catalogue connection or write back to PostgreSQL.

Copied source data remains in the audit when its criterion is left disabled.
The saved enabled flag records whether that criterion was selected for evaluation.

`changes_since` compares the saved query baseline with current matching inputs,
including added, changed and withdrawn evidence. It leaves the saved review
unchanged. A snapshot hash identifies the original values; it does not indicate
whether new evidence has appeared.

Earlier installations may retain the unused SQLite `source_use_outbox` and
PostgreSQL `usage_references` tables. Their existing rows are preserved. Runtime
code no longer writes to them, and deployment removes the web role's INSERT
permission on the PostgreSQL table. Migration 001 remains unchanged so that
existing catalogues keep the same schema checksum.

### Form guidance

Review recommendations carry a `review_basis` describing the available material:
RNA findings, publication references, a reference variant, curated source context,
a prediction or a variant annotation. The browser uses that field to describe
what is available and the next step. Publication links alone are not displayed as
extracted RNA findings. The source-backed checklist appears inside the form.

RNA forms receive the reference transcript from the assessed result. Predicted
splice effects retain their SpliceAI label; they supply no RNA assay findings or
curated strength. Functional review displays its assay context and explains the
calibration alongside the prefilled result. Existing confirmations and ENIGMA
evaluation determine which criteria contribute to the working result.

## Kohler 2026 publication source

### Shared source readers

`litevidence.ingestion.readers` provides `read_json_object` and `read_table`.
The table reader selects a CSV, TSV or XLSX loading function from the explicit
`TableProfile.format`. A profile can rename CSV/TSV headers or select Excel column
positions, worksheet and row range. Unknown options, absent columns/sheets,
duplicate headers and malformed rows are rejected. Missing cells retain their
source representation; scores and functional labels are interpreted by the
source adapter.

```python
from litevidence.ingestion.readers import read_json_object, read_table

profile = read_json_object(profile_path.read_bytes())
table = read_table(source_path.read_bytes(), profile)
for row in table.rows:
    process(row.number, row.values)
```

CSV/TSV row numbers count records from the header; Excel row numbers refer to the
original worksheet. Table rows are read as an iterator. The reader performs no
database writes and assigns no criteria or strengths.

Both MaveDB and Kohler imports use the shared JSON/CSV readers. The Kohler source
builder uses `data/phase2/kohler2026/table_profile.json` to select the original
Excel cells. Release `build_inputs` pins this profile separately from unchanged
source files. Source-specific calibration and interpretation rules remain in
their existing adapters. Import batches and form payloads are unchanged by this
reader refactor.

### Source files and import

`data/phase2/kohler2026` contains the original Table S2 workbook and supplementary
methods, an exported CSV with all source cells and worksheet row numbers, and a
JSON source profile. The release manifest pins every file. The source is Kohler
et al., Genome Medicine (2026), DOI `10.1186/s13073-026-01842-4`, licensed CC BY 4.0.

The publication adapter imports these into the same PostgreSQL catalogue:

```bash
python -m scripts.phase2_catalogue import-publication \
  data/phase2/kohler2026/metadata.json data/phase2/kohler2026/table_s2.csv
```

The 981 source rows describe 971 genomic observations. Repeated observations retain
all original rows. DNA notation, GRCh38 position/alleles and protein consequence
are checked with ARIANE's existing reference tools. There are 969 exact mappings;
rows 394 and 398 have inconsistent cDNA and genomic identities and remain unmapped.

Measurements retain separate Huang 2025 and Sahu 2025 readouts, the Hu 2024 HDR
comparison, original experiment DOIs, source assignment, raw cells and issues.
The publication represents a clinical reanalysis of those experiments. Each
functional criterion is reviewed through the existing single PS3/BS3 form;
reusing an observation through another source adds no independent evidence.

Calibration origin, control counts, combined OddsPath values, exclusions and
limitations come from Table S1, Figure S1 and Supplementary Methods. The adapter
keeps reported functional assignments as qualitative results. It applies the
publication's PAM/protection-edit and single-assay exon exclusions and checks
Strong MAVE agreement, HDR conflicts and repeated-row inconsistencies. A missing
author assignment remains without a proposal. These checks yield 524 BS3 and
30 PS3 proposals among the exact mappings. Other records remain available for
review with their reported results and explanation.

Ambry source classes, other code meanings and source points remain in the original
records. The reviewer confirms the proposed PS3/BS3 calibration under ENIGMA;
ARIANE then calculates its existing ENIGMA points. The automatic classification
is retained alongside the amended working result.

Original binary files are content-addressed snapshots referenced by the import
manifest. Preparing a form verifies their hashes as well as the metadata and CSV.
The saved prefill JSON includes the full measurement, mapping, calibration options,
source references and worksheet/method locators. A later import leaves saved
prefills readable. No additional database migration is needed for this source.

BRCA2 `c.7437T>G` provides a BS3 example outside the imported Hu 2024 score set.
BRCA2 `c.9372C>A` exercises the supported single-MAVE PS3 branch and also has Hu
HDR data. BRCA2 `c.8851G>C` shows conflicting repeated rows with no proposal.
BRCA2 `c.7964A>G` is absent from Table S2; this import adds no record for it.

## Huang 2025 functional evidence

The catalogue also imports all 6,959 alleles from Huang et al. 2025,
[DOI 10.1038/s41586-024-08388-8](https://doi.org/10.1038/s41586-024-08388-8).
The original workbook and article XML, the shared-reader profile and source
hashes are pinned in `data/phase2/release.json`. Tables S3 and S8 are joined by
exact cDNA and genomic allele, with both source row numbers. All 6,959 mappings
agree with the local reference provider.

The raw fold-change and VarCall model scores remain distinct. The functional
category and the published MAVE PS3/BS3 column must agree before a Strong
proposal is offered. Protection edits and regional calibration exceptions
remain visible for assessment. Criteria remain disabled until reviewed.

BRCA2 `c.7988A>G` is an example outside the earlier catalogue. Accepted PS3
Strong plus the current PM2 Supporting and PP3 Supporting gives six points and
LP. The publication's v1.1 total is seven points and is kept as source context.
The same Huang experiment occurs in MaveDB and the Kohler reanalysis; its
experimental identifier is retained to support overlap assessment.

Published RNA context from Table 9 now reaches the RNA form even where Table 9
assigns no PS3/BS3 code. BRCA2 `c.475G>A` exercises this path. If Table 9 explicitly
withholds a functional code, a new manual PS3/BS3 assessment must explain how
the new study addresses that existing rationale. The browser displays the
source summary and the backend checks that an assessment was recorded.

## Clinical evidence overlap

Clinical imports must retain the families, cohorts and LR components underlying
each candidate and compare them with evidence already used by ARIANE. Segregation
data included in a `PP4`/`BP5` combined LR must not be counted again through
`PP1`/`BS4`. This applies across automatic and manually reviewed criteria.
See [Segregation and combined clinical LR](manual_evidence_review.md#segregation-and-combined-clinical-lr).

This is a requirement for extending the pilot to clinical literature. The
current reviewer-confirmation check covers `PP1`/`PS4` with `PP4`/`BP5`;
source-level matching and the `BS4` check remain to be implemented and validated.
Validation must cover shared families, genuinely independent additional families
and unresolved overlap. Unknown overlap must remain unresolved in the prefill.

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
