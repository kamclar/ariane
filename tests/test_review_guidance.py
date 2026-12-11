from fastapi import FastAPI
from fastapi.testclient import TestClient
import pytest

from backend.contracts import ClassificationResult
from backend.review.rna_review import evaluate_rna_review
from backend.review.splice_ps1_review import evaluate_splice_ps1_review


def test_splice_predictions_do_not_claim_prefilled_experimental_findings():
    rna = evaluate_rna_review("BRCA2", "missense", 0.256, c_notation="c.9501G>C")
    splice = evaluate_splice_ps1_review("BRCA2", "missense", 0.256)
    assert rna["recommended"] and splice["recommended"]
    assert rna["review_basis"] == splice["review_basis"] == "prediction"
    assert rna["manual_review_prefill"] == {}
    assert not splice.get("manual_review_prefill")


def test_publication_links_are_distinguished_from_extracted_rna_findings(monkeypatch):
    monkeypatch.setattr("backend.review.rna_review.lookup_st16_table4_rna_references",
                        lambda gene, variant: {"pmids": ["12345678"], "source_row": 1})
    result = evaluate_rna_review("BRCA2", "splice_site", 0.8, c_notation="c.9501+1G>A",
                                 pvs1_result={"requires_rna": True})
    assert result["review_basis"] == "publication_references"
    prefill = result["manual_review_prefill"]
    assert prefill["source_references"] == ["https://pubmed.ncbi.nlm.nih.gov/12345678/"]
    assert prefill["transcript_result_summary"]
    assert "curated_strength" not in prefill


def test_unweighted_rna_result_is_offered_for_form_completion():
    prefill = {"transcript_result_summary": "Reported exon skipping", "source_citation": "RNA source"}
    result = evaluate_rna_review("BRCA2", "missense", 0.256,
                                 pvs1_rna_result={"review_required": True, "manual_review_prefill": prefill})
    assert result["review_basis"] == "rna_result"
    assert result["manual_review_prefill"] == prefill
    assert "curated_strength" not in result["manual_review_prefill"]


def test_incomplete_curated_record_is_not_labeled_as_an_rna_result():
    result = evaluate_rna_review("BRCA2", "missense", 0.256,
                                 pvs1_rna_result={"review_required": True, "manual_review_prefill": {}})
    assert result["review_basis"] == "source_context"
    assert result["manual_review_prefill"] == {}

@pytest.mark.parametrize(("field", "basis"), [
    ("rna_review", "prediction"),
    ("splice_ps1_review", "prediction"),
    ("initiation_review", "source_context"),
    ("protein_ps1_review", "reference_variant"),
])
def test_review_basis_survives_the_typed_classification_http_response(field, basis):
    app = FastAPI()

    @app.get("/classification", response_model=ClassificationResult)
    def classification():
        return {"variant": "BRCA2 c.9501G>C", "gene": "BRCA2", "c_notation": "c.9501G>C",
                "predicted_class": 3, field: {"recommended": True, "review_basis": basis}}

    response = TestClient(app).get("/classification")
    assert response.status_code == 200
    assert response.json()[field]["review_basis"] == basis
