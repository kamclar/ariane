from copy import deepcopy
import sqlite3

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from backend.api.evidence import router
from backend.api.session import require_ui_session
from backend.contracts.review import ManualEvidenceRequest
from backend.contracts.source_evidence import validate_source_prefill
from backend.infrastructure.review_repository import ReviewRecordRepository
from backend.integrity.checksums import canonical_json_sha256
from backend.services import literature_evidence_service as service


CONTEXT = {"gene": "BRCA2", "c_notation": "c.7448G>A", "p_notation": "p.(Ser2483Asn)"}


def source_evidence():
    payload = {"schema_version": "2.0", "variant_context": {**CONTEXT, "transcript": "NM_000059.4"},
               "calibration_options": [{"source_id": "calibration-1"}], "manual_criteria": []}
    payload["payload_sha256"] = canonical_json_sha256(payload)
    return {"phase2_source": {"snapshot": payload, "calibration_id": "calibration-1"}}


def client():
    app = FastAPI()
    app.include_router(router)
    app.dependency_overrides[require_ui_session] = lambda: None
    return TestClient(app)


def test_catalogue_not_configured_or_unavailable_is_distinct_from_no_matches(monkeypatch):
    browser = client()
    monkeypatch.delenv("ARIANE_PHASE2_DATABASE_URL", raising=False)
    assert browser.post("/ui-api/phase2-evidence/query", json=CONTEXT).json()["status"] == "not_configured"
    monkeypatch.setenv("ARIANE_PHASE2_DATABASE_URL", "configured")

    def unavailable():
        raise RuntimeError("Database is unavailable")

    monkeypatch.setattr(service, "catalogue", unavailable)
    response = browser.post("/ui-api/phase2-evidence/query", json=CONTEXT)
    assert response.status_code == 200
    assert response.json()["status"] == "unavailable"


def test_original_json_preserves_prefill_hash_after_a_browser_numeric_roundtrip():
    import json

    source = source_evidence()["phase2_source"]
    payload = source["snapshot"]
    payload["calibration_options"][0]["ranges"] = [{"bounds": [0.0, 2.5], "reported_points": 4.0}]
    payload["payload_sha256"] = canonical_json_sha256({key: value for key, value in payload.items()
                                                     if key != "payload_sha256"})
    original = json.dumps(payload)
    browser_payload = json.loads(original, parse_float=lambda value: int(float(value)) if float(value).is_integer() else float(value))
    evidence = {"phase2_source": {"snapshot": browser_payload, "calibration_id": "calibration-1"}}
    with pytest.raises(ValueError, match="hash"):
        validate_source_prefill(evidence, CONTEXT)
    evidence["phase2_source"]["snapshot_json"] = original
    validate_source_prefill(evidence, CONTEXT)
    assert type(evidence["phase2_source"]["snapshot"]["calibration_options"][0]["ranges"][0]["reported_points"]) is float
    evidence["phase2_source"]["snapshot"]["calibration_options"][0]["ranges"][0]["reported_points"] = 8
    with pytest.raises(ValueError, match="differs"):
        validate_source_prefill(evidence, CONTEXT)
    evidence["phase2_source"]["snapshot_json"] = json.dumps(evidence["phase2_source"]["snapshot"])
    with pytest.raises(ValueError, match="hash"):
        validate_source_prefill(evidence, CONTEXT)


def test_assay_scope_proposal_is_attached_only_to_the_verified_source_snapshot():
    import json
    from pathlib import Path

    source = json.loads((Path(__file__).resolve().parents[1] / "data/phase2/release.json").read_bytes())["source"]
    candidate = {"dataset": {"dataset_id": source["dataset_id"]}, "selection": {"input_refs": [
        {"kind": "source_snapshot", "sha256": source["metadata"]["sha256"]},
    ]}}
    result = service.review_candidates({"candidates": [deepcopy(candidate)]})
    assert result["candidates"][0]["review_defaults"]["assay_scope"] == "protein_only"
    candidate["selection"]["input_refs"][0]["sha256"] = "different source version"
    assert "review_defaults" not in service.review_candidates({"candidates": [candidate]})["candidates"][0]


def test_source_snapshot_is_checked_against_variant_hash_and_calibration():
    evidence = source_evidence()
    validate_source_prefill(evidence, CONTEXT)
    for changed in ("content", "variant", "calibration", "transcript"):
        damaged = deepcopy(evidence)
        source = damaged["phase2_source"]
        if changed == "content":
            source["snapshot"]["manual_criteria"] = [{"changed": True}]
        elif changed == "variant":
            source["snapshot"]["variant_context"]["c_notation"] = "c.7451T>A"
        elif changed == "transcript":
            source["snapshot"]["variant_context"]["transcript"] = "NM_000059.3"
        else:
            source["calibration_id"] = "unavailable-calibration"
        if changed in {"variant", "transcript"}:
            payload = source["snapshot"]
            payload["payload_sha256"] = canonical_json_sha256({k: v for k, v in payload.items() if k != "payload_sha256"})
        with pytest.raises(ValueError):
            validate_source_prefill(damaged, CONTEXT)


def test_manual_evidence_cannot_submit_a_tampered_source_snapshot():
    evidence = source_evidence()
    evidence["phase2_source"]["snapshot"]["schema_version"] = "unsupported"
    with pytest.raises(ValueError, match="prefill"):
        ManualEvidenceRequest(
            base_criteria=[], variant_context=CONTEXT, assessor="Reviewer", assessed_at="2026-12-08",
            manual_criteria=[{"code": "BS3", "enabled": True, "evidence": evidence,
                              "notes": "Reviewed source", "references": ["PMID:38417439"]}],
        )


def test_excluded_source_snapshot_is_also_validated():
    evidence = source_evidence()
    evidence["phase2_source"]["snapshot"]["schema_version"] = "unsupported"
    with pytest.raises(ValueError, match="prefill"):
        ManualEvidenceRequest(
            base_criteria=[], variant_context=CONTEXT, assessor="Reviewer", assessed_at="2026-12-08",
            manual_criteria=[
                {"code": "BS3", "enabled": False, "evidence": evidence},
                {"code": "PP1", "enabled": True, "notes": "Reviewed pedigree", "references": ["PMID:1"]},
            ],
        )


def test_review_snapshots_survive_approval_and_legacy_usage_rows_are_preserved(tmp_path):
    database = tmp_path / "reviews.sqlite3"
    repository = ReviewRecordRepository(database)
    evidence = source_evidence()
    arguments = dict(
        variant_context=CONTEXT, module1_result=CONTEXT,
        manual_evidence={"criteria": [{"code": "BS3", "evidence": evidence}]},
        amended_result={"predicted_class": 3}, reviewer_name="Reviewer", reviewer_role="Curator",
        review_date="2026-12-08", authenticated_account="test-account",
    )
    record = repository.create_draft(**arguments)
    digest = evidence["phase2_source"]["snapshot"]["payload_sha256"]
    with sqlite3.connect(database) as connection:
        connection.executescript("""
            CREATE TABLE source_use_outbox (
                record_id TEXT NOT NULL REFERENCES review_records(record_id),
                prefill_sha256 TEXT NOT NULL,
                delivered_at TEXT,
                PRIMARY KEY(record_id, prefill_sha256)
            );
        """)
        connection.execute("INSERT INTO source_use_outbox VALUES (?,?,NULL)", (record["record_id"], digest))
        connection.executescript("""
            CREATE TRIGGER reject_new_usage_rows BEFORE INSERT ON source_use_outbox
            BEGIN SELECT RAISE(FAIL, 'Legacy usage table is read-only'); END;
        """)
    repository = ReviewRecordRepository(database)
    draft = repository.create_draft(**arguments)
    approved = repository.approve(draft["record_id"], approver_name="Approver", approver_role="Curator",
                                  approval_comment="Reviewed", authenticated_account="test-account")
    for saved in (repository.get(record["record_id"]), draft, approved):
        assert saved["integrity_status"] == "verified"
        assert saved["manual_evidence"]["criteria"][0]["evidence"] == evidence
    with sqlite3.connect(database) as connection:
        assert connection.execute("SELECT record_id,prefill_sha256 FROM source_use_outbox").fetchall() == [
            (record["record_id"], digest),
        ]


def test_review_api_preserves_copied_source_when_its_criterion_is_disabled(tmp_path, monkeypatch):
    from backend.api.admin import require_admin
    from backend.api.review import router as review_router
    from backend.contracts import ClassificationResult

    monkeypatch.setenv("ARIANE_RUNTIME_DATA_DIR", str(tmp_path))
    monkeypatch.setenv("ARIANE_PHASE2_DATABASE_URL", "configured")

    def unavailable():
        raise AssertionError("Saving or approving a review must not call the catalogue")

    monkeypatch.setattr(service, "catalogue", unavailable)
    app = FastAPI()
    app.include_router(review_router)
    app.dependency_overrides[require_admin] = lambda: "test-account"
    module1 = ClassificationResult(variant="BRCA2 c.7448G>A", predicted_class=3, **CONTEXT)
    response = TestClient(app).post("/api/review-records", json={
        "module1_result": module1.model_dump(mode="json"), "reviewer_role": "Curator",
        "manual_evidence": {
            "base_criteria": [], "variant_context": CONTEXT, "assessor": "Reviewer", "assessed_at": "2026-12-08",
            "manual_criteria": [
                {"code": "PP1", "enabled": True, "evidence": {"likelihood_ratio": 18.7},
                 "notes": "Reviewed pedigree", "references": ["PMID:1"]},
                {"code": "BS3", "enabled": False, "evidence": source_evidence()},
            ],
        },
    })
    assert response.status_code == 200, response.text
    considered = next(item for item in response.json()["manual_evidence"]["criteria"] if item["code"] == "BS3")
    assert considered["enabled"] is False
    assert considered["evidence"]["phase2_source"] == source_evidence()["phase2_source"]
    approved = TestClient(app).post(f"/api/review-records/{response.json()['record_id']}/approve", json={
        "approver_name": "Approver", "approver_role": "Curator", "attestation_confirmed": True,
    })
    assert approved.status_code == 200, approved.text
    assert approved.json()["manual_evidence"] == response.json()["manual_evidence"]


def test_full_hu2024_path_to_an_http_prefill(tmp_path, monkeypatch):
    import os
    from pathlib import Path
    import uuid

    psycopg = pytest.importorskip("psycopg")
    pytest.importorskip("litevidence")
    from psycopg import sql
    from psycopg.conninfo import make_conninfo
    from litevidence.ingestion.pipeline import prepare_mavedb_import
    from litevidence.ingestion.policy import load_policy
    from litevidence.persistence.postgres import PostgresCatalogue

    conninfo = os.environ.get("LITEVIDENCE_TEST_DSN")
    if not conninfo:
        pytest.skip("LITEVIDENCE_TEST_DSN is required")
    name = "phase2_http_test_" + uuid.uuid4().hex
    with psycopg.connect(conninfo, autocommit=True) as connection:
        connection.execute(sql.SQL("CREATE DATABASE {}").format(sql.Identifier(name)))
    database = make_conninfo(conninfo, dbname=name)
    snapshots = tmp_path / "snapshots"
    monkeypatch.setenv("ARIANE_PHASE2_DATABASE_URL", database)
    monkeypatch.setenv("ARIANE_PHASE2_SNAPSHOT_DIR", str(snapshots))
    try:
        import litevidence

        fixtures = Path(os.environ.get("LITEVIDENCE_TEST_FIXTURES",
                        Path(litevidence.__file__).resolve().parents[1] / "tests" / "fixtures"))
        metadata = (fixtures / "mavedb_hu2024_metadata.json").read_bytes()
        scores = (fixtures / "mavedb_hu2024_scores.csv").read_bytes()
        batch = prepare_mavedb_import(metadata, scores, load_policy(), service.reference_transcript("BRCA2"),
                                     service.normalizer("BRCA2"))
        assert len(batch["mappings"]) == 462
        assert all(item["status"] == "exact_dna" for item in batch["mappings"])
        repository = PostgresCatalogue(database, snapshots)
        repository.migrate()
        repository.save_import(batch, metadata, scores)
        browser = client()
        view = browser.post("/ui-api/phase2-evidence/query", json=CONTEXT).json()
        assert view["status"] == "ready"
        assert len(view["candidates"]) == 1
        response = browser.post("/ui-api/phase2-evidence/prepare", json={
            "baseline": view["baseline"], "candidate_key": view["candidates"][0]["selection"]["key"],
        })
        assert response.status_code == 200
        prefill = response.json()
        assert len(prefill["calibration_options"]) == 7
        assert all(item["enabled"] is False and item["evidence"]["curated_strength"] == ""
                   for item in prefill["manual_criteria"])
        source = {"phase2_source": {"snapshot": prefill,
                                  "calibration_id": prefill["calibration_options"][0]["source_id"]}}
        validate_source_prefill(source, CONTEXT)
        assert repository.get_prefill(prefill["payload_sha256"]) == prefill
    finally:
        with psycopg.connect(conninfo, autocommit=True) as connection:
            connection.execute(sql.SQL("DROP DATABASE {} WITH (FORCE)").format(sql.Identifier(name)))
