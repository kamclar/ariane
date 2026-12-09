"""Validate source snapshots attached to manually assessed evidence."""

import json

from backend.integrity.checksums import canonical_json_sha256
from backend.policy.catalog import TRANSCRIPTS


def validate_source_prefill(evidence: dict, variant_context: dict | None) -> None:
    source = evidence.get("phase2_source")
    if source is None:
        return
    if not isinstance(source, dict) or not isinstance(source.get("snapshot"), dict):
        raise ValueError("The source prefill snapshot is invalid")
    payload = source["snapshot"]
    original = source.get("snapshot_json")
    if original is not None:
        try:
            restored = json.loads(original)
        except (TypeError, ValueError) as exc:
            raise ValueError("The original source snapshot is invalid") from exc
        if not isinstance(restored, dict) or restored != payload:
            raise ValueError("The source snapshot differs from its original JSON")
        payload = restored
    digest = payload.get("payload_sha256")
    if payload.get("schema_version") != "2.0" or digest != canonical_json_sha256(
        {key: value for key, value in payload.items() if key != "payload_sha256"}
    ):
        raise ValueError("The source prefill version or content hash does not match")
    query = payload.get("variant_context", {})
    if not isinstance(query, dict) or not variant_context or any(query.get(key) != variant_context.get(key)
                                  for key in ("gene", "c_notation", "p_notation")):
        raise ValueError("Source prefill belongs to a different assessed variant")
    if query.get("transcript") != TRANSCRIPTS.get(query.get("gene")):
        raise ValueError("Source prefill uses a different reference transcript")
    options = payload.get("calibration_options")
    if not isinstance(options, list) or not all(isinstance(item, dict) for item in options):
        raise ValueError("The source calibration options are invalid")
    choices = {item.get("source_id") for item in options if isinstance(item.get("source_id"), str)}
    if not isinstance(source.get("calibration_id"), str) or source["calibration_id"] not in choices:
        raise ValueError("The selected calibration is absent from the source snapshot")
    source["snapshot"] = payload
