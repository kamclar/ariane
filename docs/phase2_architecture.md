# Phase 2 architecture

Implemented paths cover Hu 2024 functional scores, the Kohler 2026 publication
table and existing curated review context. Literature extraction into the shared
catalogue and cross-study candidate grouping remain planned. Dashed arrows show
the planned literature integration.

```mermaid
flowchart TB
    Structured["MaveDB and publication tables"]
    Literature["Publications and supplements"]
    Literature --> Extraction["Corpus, acquisition, text preparation and extraction"]
    Extraction --> Prototype["Literature prototype SQLite"]

    subgraph Library["litevidence"]
        Adapters["Source adapters and table readers"]
        Validation["Reference and variant checks, mapping and duplicate handling"]
        Batches["Immutable import batches with processing versions"]
        PostgreSQL[("PostgreSQL: facts, mappings, calibrations and prefills")]
        Files[("Original source files with SHA-256 hashes")]
        subgraph Facade["Library facade"]
            Find["find_candidates: facts and selection descriptors<br/>Cross-study grouping and conflict handling planned"]
            Prepare["prepare_prefill: verify inputs and save snapshot"]
            Changes["changes_since: compare current inputs with saved baseline"]
        end
        Adapters --> Validation --> Batches --> PostgreSQL
        Adapters --> Files
        PostgreSQL --> Find --> Prepare
        Files -->|"Verify source hashes"| Prepare
        Prepare -->|"Store immutable snapshot"| PostgreSQL
        PostgreSQL --> Changes
    end

    Structured --> Adapters
    Prototype -. "Planned core adapter" .-> Validation

    subgraph Ariane["ARIANE"]
        Curated["Existing curated RNA, Fanconi and reference context"]
        ContextAdapters["Source-specific form adapters"]
        Prefill["Shared form input: code, evidence, notes and references"]
        Review["User checks, edits, confirms or excludes evidence"]
        Module1["Original Module 1 result"]
        Rules["ENIGMA eligibility, strengths and evidence interactions"]
        Amended["Amended working result"]
        FollowUp["Further evidence requests from the working result"]
        Approved["Variant-specific approved review summaries"]
        Records[("Review SQLite: original snapshot, user decisions and results")]
        Notice["Show changes while retaining saved values"]
        Curated --> ContextAdapters --> Prefill
        Prefill --> Review --> Rules --> Amended
        Module1 --> Rules
        Review --> Records
        Module1 --> Records
        Amended --> Records
        Amended --> FollowUp
        Records --> Approved --> Review
        Notice --> Review
    end

    Prepare -->|"Snapshot with disabled criteria"| Prefill
    Records -->|"Read saved query baseline"| Changes
    Changes --> Notice
```

`litevidence` owns its PostgreSQL schema, migrations, source files and catalogue
operations. ARIANE supplies the reference context, owns criterion decisions and
saves review records in SQLite. Catalogue access performs no literature downloads
or model inference during classification.

All form adapters supply the same browser input to `prefillManualCriterion`.
They retain their source-specific checks and provenance. Existing curated files
remain valid inputs while their eventual catalogue import is developed.

`prepare_prefill` stores the immutable snapshot before returning it. ARIANE
retains the complete snapshot with its hash and the user's edits in the review.
Review persistence requires one SQLite transaction. There is no usage-reference
delivery queue or review write back to PostgreSQL.

`changes_since` reruns the variant query and compares its input set with the
saved baseline. New, changed, withdrawn and no-longer-matching inputs are reported
without replacing confirmed values. The hash of an old snapshot remains stable.

The literature adapter must enter before reference and mapping checks. Its
extracted fields retain their source locations and missing-value states.
Planned cross-study grouping belongs to candidate assembly: results will expose
known shared observations, reanalysis, conflicts and unresolved independence.
ARIANE will continue to determine which evidence can be combined under ENIGMA.


## Browser review workflow

The original automatic result is followed by source-backed review forms.
The working result lists the criteria retained after evidence interactions.
Further evidence requests appear below that result and use its current
classification, retained criteria and recalculated VUS explanation. Accepted
RNA evidence removes redundant requests for RNA and splice comparisons.

Approved reviews are looked up by the normalized gene and coding HGVS expression.
The browser summary shows the stated approver, approval date, assessed criteria,
transcript, policy and application versions, and source snapshot hashes. Approval
applies to the recorded variant review. It does not grant study-wide calibration
approval. History lookup does not copy an old classification into the current run.
Full records retain reviewer authentication; public browser summaries exclude
evidence notes, clinical details, approval comments and account identifiers.
