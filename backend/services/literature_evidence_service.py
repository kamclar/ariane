"""Connect the optional evidence catalogue to ARIANE's reference provider."""

import json
import os
from pathlib import Path
import sqlite3

from hgvs.exceptions import HGVSParseError
from hgvs.parser import Parser

from backend.lookups.coordinates import resolve_variant
from backend.variant_processing.hgvs import protein_notations_compatible
from backend.variant_processing.hgvs_engine import derive_protein_consequence
from backend.variant_processing.hgvs_provider import load_panel_provider
from backend.variant_processing.variant_input import normalize_variant_input


def configured() -> bool:
    return bool(os.environ.get("ARIANE_PHASE2_DATABASE_URL"))


def review_candidates(result: dict) -> dict:
    release = json.loads((Path(__file__).resolve().parents[2] / "data/phase2/release.json").read_bytes())
    sources = [release["source"], *release.get("additional_sources", [])]
    for candidate in result.get("candidates", []):
        for source in sources:
            if candidate["dataset"]["dataset_id"] == source["dataset_id"] and any(
                item["kind"] == "source_snapshot" and item["sha256"] == source["metadata"]["sha256"]
                for item in candidate["selection"]["input_refs"]
            ):
                candidate["review_defaults"] = dict(source.get("review_defaults", {}))
    return result


def catalogue():
    from litevidence.persistence.postgres import PostgresCatalogue
    from litevidence.service import EvidenceCatalogue

    conninfo = os.environ.get("ARIANE_PHASE2_DATABASE_URL")
    snapshots = os.environ.get("ARIANE_PHASE2_SNAPSHOT_DIR")
    if not conninfo or not snapshots:
        raise RuntimeError("The evidence catalogue connection and snapshot directory must be configured")
    return EvidenceCatalogue(PostgresCatalogue(conninfo, Path(snapshots)))


def reference_transcript(gene: str):
    from litevidence.domain.catalogue import ReferenceTranscript

    panel = load_panel_provider()
    transcript = panel.gene_to_transcript[gene]
    identity = panel.data_provider.get_tx_identity_info(transcript)
    sequence = panel.seqfetcher.fetch_seq(transcript)
    return ReferenceTranscript(
        gene=gene, transcript=transcript, protein_accession=panel.transcript_to_protein[transcript],
        cds_sequence=sequence[identity["cds_start_i"]:identity["cds_end_i"]],
        provenance=panel.provenance,
    )


def normalizer(gene: str):
    from litevidence.domain.catalogue import NormalizedVariant

    def normalize(c_notation: str, supplied_protein: str | None):
        result = derive_protein_consequence(gene, c_notation)
        return NormalizedVariant(
            gene=result.gene, transcript=result.transcript, c_notation=result.canonical_c_notation,
            p_notation=result.p_notation, sequence_verified=result.consequence_status.startswith("sequence_derived"),
            protein_agrees=protein_notations_compatible(supplied_protein, result.p_notation)
            if supplied_protein else None,
        )

    return normalize


def publication_normalizer(gene: str):
    from litevidence.domain.catalogue import NormalizedVariant

    parser = Parser()
    panel = load_panel_provider()
    protein_accession = panel.transcript_to_protein[panel.gene_to_transcript[gene]]

    def normalize(c_notation: str, supplied_protein: str | None, genomic_notation: str):
        result = normalize_variant_input(gene, c_notation)
        coords = resolve_variant(gene, result.c_notation).grch38
        if not coords or f"chr{coords.chrom}:{coords.pos}:{coords.ref}>{coords.alt}" != genomic_notation:
            raise ValueError("Published cDNA and GRCh38 coordinates disagree or cannot both be verified")
        protein = supplied_protein if supplied_protein not in {"NA", "p.NA", "p.Intronic", "p.--PAM", ""} else None
        if protein:
            try:
                protein = str(parser.parse_hgvs_variant(f"{protein_accession}:{protein}")).split(":", 1)[1]
            except HGVSParseError as exc:
                raise ValueError("The published protein notation could not be parsed") from exc
        return NormalizedVariant(gene=gene, transcript=result.reference_transcript,
            c_notation=result.c_notation, p_notation=result.p_notation, sequence_verified=True,
            protein_agrees=protein_notations_compatible(protein, result.p_notation) if protein else None)

    return normalize


def variant_query(gene: str, c_notation: str) -> dict:
    result = derive_protein_consequence(gene, c_notation)
    reference = reference_transcript(result.gene)
    return {"gene": result.gene, "transcript": result.transcript,
            "c_notation": result.canonical_c_notation, "p_notation": result.p_notation,
            "cds_sha256": reference.identity()["cds_sha256"]}


def validate_baseline(baseline: dict) -> None:
    query = baseline.get("query")
    if not isinstance(query, dict) or not isinstance(query.get("gene"), str) or not isinstance(query.get("c_notation"), str):
        raise ValueError("An assessed variant is required")
    if query != variant_query(query["gene"], query["c_notation"]):
        raise ValueError("The assessed variant or reference changed; reload the evidence")


def deliver_pending_uses(repository, *, record_id: str | None = None) -> int:
    if not configured():
        return 0
    delivered = 0
    try:
        pending = repository.pending_source_uses(record_id=record_id)
    except sqlite3.Error:
        return 0
    for event in pending:
        try:
            catalogue().record_use(event["record_id"], event["prefill_sha256"])
            repository.mark_source_use_delivered(event["record_id"], event["prefill_sha256"])
        except (ImportError, RuntimeError, ValueError, sqlite3.Error):
            break
        delivered += 1
    return delivered
