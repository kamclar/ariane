import json
from pathlib import Path
import sqlite3

from fastapi import FastAPI
from fastapi.testclient import TestClient

from backend.api.review_history import router
from backend.api.session import require_ui_session
from backend.infrastructure.review_repository import ReviewRecordRepository


CONTEXT = {"gene": "BRCA1", "c_notation": "c.5366C>T", "p_notation": "p.(Ala1789Val)"}


def approved_record(repository, *, context=CONTEXT):
    draft = repository.create_draft(
        variant_context=context,
        module1_result={"reference_transcript": "NM_007294.4"},
        manual_evidence={"criteria": [{"code": "PP1", "enabled": True,
                            "notes": "PRIVATE_PATIENT_TEXT", "evidence": {"family_id": "PRIVATE_FAMILY"}}]},
        amended_result={"manual_criteria": [{"code": "PP1", "applies": True, "selected_strength": "Strong"}],
                        "effective_criteria": [{"name": "PP1", "applies": True}]},
        reviewer_name="Test assessor", reviewer_role="Variant curator", review_date="2026-12-11",
        authenticated_account="PRIVATE_ACCOUNT",
    )
    return repository.approve(draft["record_id"], approver_name="Test curator", approver_role="Variant curator",
                              approval_comment="PRIVATE_APPROVAL_COMMENT", authenticated_account="PRIVATE_ACCOUNT")


def client(monkeypatch, path: Path):
    monkeypatch.setenv("ARIANE_RUNTIME_DATA_DIR", str(path))
    app = FastAPI()
    app.include_router(router)
    app.dependency_overrides[require_ui_session] = lambda: None
    return TestClient(app)


def test_approved_history_is_variant_specific_and_excludes_private_record_details(tmp_path, monkeypatch):
    repository = ReviewRecordRepository(tmp_path / "review_records.sqlite3")
    first = approved_record(repository)
    approved_record(repository, context={**CONTEXT, "c_notation": "c.5366C>A"})
    response = client(monkeypatch, tmp_path).post("/ui-api/review-history/approved", json=CONTEXT)
    assert response.status_code == 200, response.text
    records = response.json()["records"]
    assert len(records) == 1 and records[0]["record_id"] == first["record_id"]
    assert records[0]["approver_name"] == "Test curator"
    assert records[0]["scope"] == "variant_review"
    assert records[0]["criteria"][0]["code"] == "PP1"
    assert records[0]["reference_transcript"] == "NM_007294.4"
    assert "PRIVATE_" not in json.dumps(records)
    assert "module1_result" not in records[0] and "manual_evidence" not in records[0]


def test_history_has_no_database_creation_side_effect_when_there_are_no_records(tmp_path, monkeypatch):
    response = client(monkeypatch, tmp_path).post("/ui-api/review-history/approved", json=CONTEXT)
    assert response.status_code == 200 and response.json() == {"records": []}
    assert not (tmp_path / "review_records.sqlite3").exists()


def test_modified_approved_record_is_not_reported_as_a_verified_approval(tmp_path, monkeypatch):
    path = tmp_path / "review_records.sqlite3"
    record = approved_record(ReviewRecordRepository(path))
    with sqlite3.connect(path) as connection:
        connection.execute("UPDATE review_records SET reviewer_name = ? WHERE record_id = ?",
                           ("Changed name", record["record_id"]))
    response = client(monkeypatch, tmp_path).post("/ui-api/review-history/approved", json=CONTEXT)
    assert response.status_code == 503
    assert "records" not in response.json()


def test_review_history_keeps_the_browser_session_requirement(monkeypatch, tmp_path):
    monkeypatch.setenv("ARIANE_RUNTIME_DATA_DIR", str(tmp_path))
    app = FastAPI()
    app.include_router(router)
    response = TestClient(app).post("/ui-api/review-history/approved", json=CONTEXT)
    assert response.status_code == 401



def test_browser_review_history_is_not_advertised_as_a_public_api():
    app = FastAPI()
    app.include_router(router)
    assert "/ui-api/review-history/approved" not in app.openapi()["paths"]
