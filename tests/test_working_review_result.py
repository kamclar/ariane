from fastapi import FastAPI
from fastapi.testclient import TestClient

from backend.api.manual import create_manual_router
from backend.services.manual_evidence_service import ManualEvidenceService
from backend.api.session import require_ui_session


def test_working_result_exposes_only_criteria_retained_after_rna_interactions():
    app = FastAPI()
    app.include_router(create_manual_router(service=ManualEvidenceService(), audit=lambda *args, **kwargs: None))
    app.dependency_overrides[require_ui_session] = lambda: None
    payload = {
        "base_criteria": [
            {"name": "PP3", "applies": True, "strength": "Supporting", "points": 1},
            {"name": "PM2", "applies": True, "strength": "Supporting", "points": 1},
        ],
        "manual_criteria": [{
            "code": "PVS1_RNA", "enabled": True,
            "evidence": {
                "assay_scope": "mrna_only", "rna_conclusion": "damaging",
                "functional_transcript_remaining": "absent_or_minimal",
                "curated_strength": "Very Strong", "transcript_accession": "NM_007294.4",
                "tissue_or_cell_type": "blood", "nmd_assessed": "yes",
            },
            "notes": "RNA assay reviewed with transcript and NMD details.",
            "references": ["Internal RNA report"],
        }],
        "assessor": "Test reviewer", "assessed_at": "2026-12-11",
    }
    response = TestClient(app).post("/ui-api/manual-evidence/evaluate", json=payload)
    assert response.status_code == 200, response.text
    result = response.json()
    criteria = {item["name"]: item for item in result["effective_criteria"]}
    assert set(criteria) == {"PM2", "PVS1_RNA"}
    assert criteria["PM2"]["evidence_origin"] == "automatic"
    assert criteria["PVS1_RNA"]["evidence_origin"] == "user_review"
    assert sum(item["points"] for item in criteria.values()) == result["total_points"] == 9
    assert result["evidence_interactions"][0]["suppressed"] == ["PP3"]
