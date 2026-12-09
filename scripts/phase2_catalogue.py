"""Local catalogue migration, import and usage-reference delivery."""

import argparse
from collections import Counter
import json
from pathlib import Path

from backend.infrastructure.review_repository import ReviewRecordRepository
from backend.services.literature_evidence_service import (
    catalogue, deliver_pending_uses, normalizer, reference_transcript,
)


def main():
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("migrate")
    command = sub.add_parser("import")
    command.add_argument("metadata", type=Path)
    command.add_argument("scores", type=Path)
    sub.add_parser("deliver-uses")
    args = parser.parse_args()
    if args.command == "deliver-uses":
        print(json.dumps({"delivered": deliver_pending_uses(ReviewRecordRepository())}))
        return
    store = catalogue().repository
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
