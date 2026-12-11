"""Variant-level summaries of approved reviews for the browser workflow."""

from __future__ import annotations

import logging
import sqlite3

from fastapi import APIRouter, Depends, HTTPException

from backend.api.session import require_ui_session
from backend.contracts.review import ManualVariantContext
from backend.infrastructure.review_repository import DEFAULT_DATABASE_NAME, ReviewRecordRepository
from backend.infrastructure.runtime_data import runtime_data_path


router = APIRouter(prefix="/ui-api/review-history", dependencies=[Depends(require_ui_session)], include_in_schema=False)
logger = logging.getLogger("ariane.audit")


def approval_summary(record: dict) -> dict:
    enabled = {item["code"] for item in record["manual_evidence"].get("criteria", []) if item.get("enabled")}
    included_codes = {item["name"] for item in record["amended_result"].get("effective_criteria", [])}
    assessments = [
        {**{key: item.get(key) for key in ("code", "applies", "selected_strength")},
         "included": ("PS1" if item["code"] == "PS1_PROTEIN" else item["code"]) in included_codes
         if "effective_criteria" in record["amended_result"] else None}
        for item in record["amended_result"].get("manual_criteria", []) if item["code"] in enabled
    ]
    snapshots = sorted({
        item["evidence"]["phase2_source"]["snapshot"]["payload_sha256"]
        for item in record["manual_evidence"].get("criteria", [])
        if item.get("enabled") and item.get("evidence", {}).get("phase2_source")
    })
    return {
        "record_id": record["record_id"], "version": record["version"],
        "variant_key": record["variant_key"], "approved_at": record["created_at"],
        "approver_name": record["reviewer_name"], "approver_role": record["reviewer_role"],
        "scope": "variant_review", "criteria": assessments, "source_snapshot_hashes": snapshots,
        "reference_transcript": record["module1_result"].get("reference_transcript", ""),
        "app_version": record["app_version"], "policy": record["policy"],
        "content_sha256": record["hashes"]["content_sha256"],
    }


@router.post("/approved")
async def approved_variant_reviews(context: ManualVariantContext):
    try:
        path = runtime_data_path(DEFAULT_DATABASE_NAME)
        if not path.exists():
            return {"records": []}
        records = ReviewRecordRepository(path).approved_for_variant(context.gene, context.c_notation)
        return {"records": [approval_summary(record) for record in records]}
    except (OSError, sqlite3.Error, RuntimeError, ValueError, KeyError) as exc:
        logger.exception("Approved review summaries could not be loaded")
        raise HTTPException(status_code=503, detail="Previous approvals could not be checked.") from exc
