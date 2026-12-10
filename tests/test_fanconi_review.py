from copy import deepcopy

from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from backend.api.manual import create_manual_router
from backend.api.session import require_ui_session
from backend.contracts.review import ManualEvidenceRequest
from backend.reference_data.fanconi import load_fanconi_cases
from backend.review.fanconi_review import _case_index, fanconi_review
from backend.review.strength import suggest_strength
from backend.services.manual_evidence_service import ManualEvidenceService


CONTEXT = {"gene": "BRCA2", "c_notation": "c.7964A>G", "p_notation": "p.(Gln2655Arg)"}


def test_full_reference_tables_are_mapped_without_losing_cases():
    for gene, cases, variants in (("BRCA1", 8, 9), ("BRCA2", 57, 49)):
        source = load_fanconi_cases(gene)
        index = _case_index(gene)["index"]
        assert len(source["cases"]) == cases
        assert len(index) == variants
        assert {case["case_id"] for case in source["cases"]} == {
            case["case_id"] for records in index.values() for case in records
        }


def test_q2655r_keeps_one_patient_with_both_publications_and_the_second_allele():
    result = fanconi_review(**CONTEXT)
    assert len(result["cases"]) == 1
    case = result["cases"][0]
    assert case["other_allele"]["c_notation"] == "c.2830A>T"
    assert case["other_allele"]["reported_classification"] == "Class 5"
    assert case["references"] == ["https://pubmed.ncbi.nlm.nih.gov/11430722/",
                                   "https://pubmed.ncbi.nlm.nih.gov/20608899/"]
    assert case["cancer_diagnosis"] == "Medulloblastoma (3.5)"
    assert case["source_row"] == 32
    assert case["protein_annotation_agrees"] is True
    prefill = result["manual_criterion"]
    assert prefill["enabled"] is False
    assert prefill["evidence"]["evidence_points"] is None
    assert prefill["evidence"]["cooccurring_variant_classification_basis"] == "not_assessed"
    assert prefill["evidence"]["vua_benign_population_review"] == "not_assessed"
    assert prefill["evidence"]["fanconi_source"]["source_sha256"] == result["source"]["sha256"]
    assert suggest_strength("PM3", prefill["evidence"]) is None


def test_homozygous_alleles_do_not_duplicate_a_case_and_relatives_are_preserved():
    result = fanconi_review("BRCA1", "c.1115G>A", "p.(Trp372Ter)")
    assert [case["reported_patient_id"] for case in result["cases"]] == ["A.II.1", "A.II.4"]
    assert result["manual_criterion"]["evidence"]["evidence_points"] is None


def test_hgvs_aliases_match_and_an_unrelated_allele_does_not():
    deletion = fanconi_review("BRCA2", "c.5946del", "p.(Ser1982ArgfsTer22)")
    assert deletion["cases"]
    assert any(case["assessed_allele"]["c_notation"] == "c.5946delT" for case in deletion["cases"])
    unrelated = fanconi_review("BRCA2", "c.7523G>T", "p.(Gly2508Val)")
    assert unrelated["status"] == "ready"
    assert unrelated["cases"] == []
    with pytest.raises(ValueError, match="protein consequence"):
        fanconi_review("BRCA2", "c.7964A>G", "p.(Gln2655Pro)")


def test_response_changes_do_not_modify_the_shared_source():
    first = fanconi_review(**CONTEXT)
    first["cases"][0]["other_allele"]["c_notation"] = "changed"
    first["source"]["sha256"] = "changed"
    assert fanconi_review(**CONTEXT)["cases"][0]["other_allele"]["c_notation"] == "c.2830A>T"
    assert fanconi_review(**CONTEXT)["source"]["sha256"] != "changed"


def test_source_context_does_not_award_pm3_until_manual_requirements_are_met():
    prefill = fanconi_review(**CONTEXT)["manual_criterion"]
    evidence = deepcopy(prefill["evidence"])
    evidence["evidence_points"] = 2
    assert suggest_strength("PM3", evidence) is None
    evidence["cooccurring_variant_classification_basis"] = "vcep_specifications"
    assert suggest_strength("PM3", evidence) is None
    evidence["vua_benign_population_review"] = "does_not_meet"
    assert suggest_strength("PM3", evidence) == "Moderate"
    request = ManualEvidenceRequest(base_criteria=[], variant_context=CONTEXT, assessor="Reviewer",
        assessed_at="2026-12-09", manual_criteria=[{**prefill, "enabled": True, "evidence": evidence}])
    result = ManualEvidenceService().evaluate(request)
    assert result.total_points == 2
    assert result.predicted_class == 3


def test_fanconi_context_api_does_not_need_the_phase2_database(monkeypatch):
    monkeypatch.delenv("ARIANE_PHASE2_DATABASE_URL", raising=False)
    app = FastAPI()
    app.include_router(create_manual_router(service=ManualEvidenceService(), audit=lambda *args, **kwargs: None))
    app.dependency_overrides[require_ui_session] = lambda: None
    client = TestClient(app)
    response = client.post("/ui-api/manual-evidence/fanconi", json=CONTEXT)
    assert response.status_code == 200
    assert response.json()["cases"][0]["case_id"] == "supplementary-table-9:32"
    response = client.post("/ui-api/manual-evidence/fanconi", json={**CONTEXT, "p_notation": "p.(Gln2655Pro)"})
    assert response.status_code == 422

    def unavailable(*args):
        raise RuntimeError("Invalid source")

    monkeypatch.setattr("backend.services.manual_evidence_service.fanconi_review", unavailable)
    response = client.post("/ui-api/manual-evidence/fanconi", json=CONTEXT)
    assert response.status_code == 503
