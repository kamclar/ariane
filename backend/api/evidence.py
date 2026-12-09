"""Variant-specific experimental evidence for the manual review forms."""

from fastapi import APIRouter, HTTPException
from pydantic import BaseModel, Field

from backend.api.routing import PairedApiRoutes
from backend.services import literature_evidence_service as evidence


class EvidenceQuery(BaseModel):
    gene: str = Field(max_length=20)
    c_notation: str = Field(min_length=1, max_length=1000)


class EvidenceSelection(BaseModel):
    baseline: dict
    candidate_key: str = Field(max_length=1000)


class EvidenceBaseline(BaseModel):
    baseline: dict


router = APIRouter()
paired = PairedApiRoutes(router)


@paired.post("/phase2-evidence/query")
def query_evidence(request: EvidenceQuery):
    if not evidence.configured():
        return {"status": "not_configured", "candidates": []}
    try:
        return evidence.review_candidates(
            evidence.catalogue().find_candidates(evidence.variant_query(request.gene, request.c_notation))
        )
    except ValueError as exc:
        raise HTTPException(status_code=422, detail=str(exc)) from exc
    except (ImportError, RuntimeError):
        return {"status": "unavailable", "candidates": [], "message": "The evidence catalogue is unavailable."}


@paired.post("/phase2-evidence/prepare")
def prepare_evidence(request: EvidenceSelection):
    try:
        evidence.validate_baseline(request.baseline)
        return evidence.catalogue().prepare_prefill(request.baseline, request.candidate_key)
    except ValueError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except (ImportError, RuntimeError) as exc:
        raise HTTPException(status_code=503, detail="The evidence catalogue is unavailable.") from exc


@paired.post("/phase2-evidence/changes")
def evidence_changes(request: EvidenceBaseline):
    try:
        evidence.validate_baseline(request.baseline)
        return evidence.catalogue().changes_since(request.baseline)
    except ValueError as exc:
        raise HTTPException(status_code=409, detail=str(exc)) from exc
    except (ImportError, RuntimeError) as exc:
        raise HTTPException(status_code=503, detail="The evidence catalogue is unavailable.") from exc
