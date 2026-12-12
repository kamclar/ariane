"""Local catalogue migration and import."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path

from backend.services.literature_evidence_service import (
    catalogue, normalizer, publication_normalizer, reference_transcript, variant_query,
)

def check_release(evidence):
    release = json.loads((Path(__file__).resolve().parents[1] / "data/phase2/release.json").read_bytes())
    expected = release["validation"]
    with evidence.repository.connection() as connection:
        rows = connection.execute(
            "SELECT v.status, count(*) AS n FROM litevidence.variant_mappings v "
            "JOIN litevidence.import_batches b USING (batch_id) "
            "WHERE b.dataset_id=%s AND b.status='active' GROUP BY v.status",
            (release["source"]["dataset_id"],),
        ).fetchall()
    if {row["status"]: row["n"] for row in rows} != {"exact_dna": expected["rows"]}:
        raise ValueError("The imported mappings do not match the pinned release")
    result = evidence.find_candidates(variant_query(expected["gene"], expected["c_notation"]))
    candidates = [item for item in result["candidates"]
                  if item["dataset"]["dataset_id"] == release["source"]["dataset_id"]]
    if len(candidates) != 1:
        raise ValueError("The example variant must have one matching candidate")
    candidate = candidates[0]
    if not math.isclose(candidate["measurement"]["score"], expected["score"], rel_tol=1e-12):
        raise ValueError("The example score differs from the source")
    prefill = evidence.prepare_prefill(result["baseline"], candidate["selection"]["key"])
    if len(prefill["calibration_options"]) != expected["calibrations"]:
        raise ValueError("Calibration alternatives are incomplete")
    if any(item["enabled"] or item["evidence"]["curated_strength"] for item in prefill["manual_criteria"]):
        raise ValueError("A source prefill must leave criteria and strengths unselected")
    print(json.dumps({"status": "ready", "mapped_rows": expected["rows"],
                      "variant": f"{expected['gene']} {expected['c_notation']}",
                      "score": candidate["measurement"]["score"],
                      "calibrations": len(prefill["calibration_options"])}))
    for source in release.get("additional_sources", []):
        expected = source["validation"]
        with evidence.repository.connection() as connection:
            rows = connection.execute(
                "SELECT v.status, count(*) AS n FROM litevidence.variant_mappings v "
                "JOIN litevidence.import_batches b USING (batch_id) "
                "WHERE b.dataset_id=%s AND b.status='active' GROUP BY v.status", (source["dataset_id"],),
            ).fetchall()
        if {row["status"]: row["n"] for row in rows} != expected["mapping_status"]:
            raise ValueError("Publication mappings differ from the pinned release")
        result = evidence.find_candidates(variant_query(expected["gene"], expected["c_notation"]))
        candidates = [item for item in result["candidates"] if item["dataset"]["dataset_id"] == source["dataset_id"]]
        if len(candidates) != 1 or candidates[0]["measurement"]["reported_criterion"] != expected["criterion"]:
            raise ValueError("The publication example differs from its source profile")
        prefill = evidence.prepare_prefill(result["baseline"], candidates[0]["selection"]["key"])
        if any(item["enabled"] or item["evidence"]["curated_strength"] for item in prefill["manual_criteria"]):
            raise ValueError("A publication prefill selected a criterion")
        print(json.dumps({"status": "ready", "source": source["dataset_id"],
                          "mapping_status": expected["mapping_status"]}))


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("migrate")
    sub.add_parser("check")
    command = sub.add_parser("import")
    command.add_argument("metadata", type=Path)
    command.add_argument("scores", type=Path)
    command = sub.add_parser("import-publication")
    command.add_argument("metadata", type=Path)
    command.add_argument("scores", type=Path)
    args = parser.parse_args()
    evidence = catalogue()
    if args.command == "check":
        check_release(evidence)
        return
    store = evidence.repository
    if args.command == "migrate":
        store.migrate()
        print("Catalogue schema 1 is ready.")
        return
    if args.command == "import-publication":
        from litevidence.sources import huang2025, kohler2026

        metadata, scores = args.metadata.read_bytes(), args.scores.read_bytes()
        readers = {source.DATASET: source.prepare_import for source in (kohler2026, huang2025)}
        dataset_id = json.loads(metadata)["dataset"]["dataset_id"]
        if dataset_id not in readers:
            raise ValueError("The publication reader is not registered")
        batch = readers[dataset_id](metadata, scores, reference_transcript("BRCA2"), publication_normalizer("BRCA2"))
        resources = {}
        for item in batch["source_resources"]:
            path = (args.metadata.parent / item["path"]).resolve()
            if not path.is_relative_to(args.metadata.parent.resolve()):
                raise ValueError("A source resource lies outside the import directory")
            resources[item["sha256"]] = path.read_bytes()
        store.save_import(batch, metadata, scores, resources=resources)
        print(json.dumps({"batch_id": batch["batch_id"], "rows": len(batch["measurements"]),
            "mapping_status": dict(Counter(item["status"] for item in batch["mappings"]))}))
        return
    from litevidence.ingestion.pipeline import prepare_mavedb_import
    from litevidence.ingestion.policy import load_policy
    from litevidence.sources.mavedb import describe_score_set

    metadata, scores = args.metadata.read_bytes(), args.scores.read_bytes()
    dataset = describe_score_set(metadata)
    if len(dataset.genes) != 1:
        raise ValueError("One reference gene is required for this import")
    gene = dataset.genes[0]
    policy = load_policy()
    decision = policy.select(dataset)
    if decision.action != "import_measurements":
        raise ValueError(f"Score collection is not selected: {decision.reason}")
    batch = prepare_mavedb_import(metadata, scores, policy, reference_transcript(gene), normalizer(gene))
    store.save_import(batch, metadata, scores)
    print(json.dumps({"batch_id": batch["batch_id"], "rows": len(batch["measurements"]),
                      "mapping_status": dict(Counter(item["status"] for item in batch["mappings"]))}))


if __name__ == "__main__":
    main()
