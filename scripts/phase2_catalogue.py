"""Local catalogue migration, import and usage-reference delivery."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path

from backend.infrastructure.review_repository import ReviewRecordRepository
from backend.services.literature_evidence_service import (
    catalogue, deliver_pending_uses, normalizer, reference_transcript, variant_query,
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
    if len(result["candidates"]) != 1:
        raise ValueError("The example variant must have one matching candidate")
    candidate = result["candidates"][0]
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


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("migrate")
    sub.add_parser("check")
    command = sub.add_parser("import")
    command.add_argument("metadata", type=Path)
    command.add_argument("scores", type=Path)
    sub.add_parser("deliver-uses")
    args = parser.parse_args()
    if args.command == "deliver-uses":
        print(json.dumps({"delivered": deliver_pending_uses(ReviewRecordRepository())}))
        return
    evidence = catalogue()
    if args.command == "check":
        check_release(evidence)
        return
    store = evidence.repository
    if args.command == "migrate":
        store.migrate()
        print("Catalogue schema 1 is ready.")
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
