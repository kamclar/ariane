import pytest

from backend.reference_data.table9 import table9_lookup_ps3_bs3
from backend.review.rna_review import evaluate_rna_review
from backend.review.validation import manual_criterion_statuses
from tests.dag_test_support import classify_with_dag
from tests.test_frontend_javascript import PHASE2_RECOMMENDATION, run_javascript


def test_published_rna_reaches_the_form_when_table9_withholds_the_protein_code():
    result = classify_with_dag(
        gene="BRCA2", c_notation="c.475G>A", variant_type="missense",
        p_notation="p.(Val159Met)", spliceai_score=0.9,
    )
    assert not {"PS3", "BS3", "PVS1_RNA"} & result["criteria"].keys()
    assert result["rna_review"]["review_basis"] == "rna_result"
    prefill = result["rna_review"]["manual_review_prefill"]
    assert "exon 5" in prefill["transcript_result_summary"].lower()
    assert prefill["source_references"] == ["https://pubmed.ncbi.nlm.nih.gov/18489799/"]
    assert "curated_strength" not in prefill


def test_published_rna_is_available_without_a_splice_prediction():
    review = evaluate_rna_review(
        "BRCA2", "missense", None, c_notation="c.475G>A",
        table9_result=table9_lookup_ps3_bs3("BRCA2", "c.475G>A"),
    )
    assert review["recommended"]
    assert review["review_basis"] == "rna_result"
    assert review["priority"] == "high"


@pytest.mark.parametrize("variant", ["c.8723T>G", "c.9104A>C"])
def test_a_new_functional_assessment_must_address_the_existing_table9_rationale(variant):
    evidence = {
        "assay_scope": "combined_mrna_protein", "functional_conclusion": "normal",
        "calibration_status": "reviewed_under_enigma_vcep", "curated_strength": "Strong",
        "pathogenic_and_benign_controls_confirmed": True, "assay_name": "New study",
        "source_citation": "Published study", "calibration_summary": "Reviewed controls",
        "variant_result_summary": "Normal function", "functional_reviewed_by": "Reviewer",
    }
    item = {"code": "BS3", "enabled": True, "notes": "Functional evidence review",
            "references": ["Published study"], "evidence": evidence}
    context = {"gene": "BRCA2", "c_notation": variant}
    status = manual_criterion_statuses([], [item], context)[0]
    assert status["status"] == "incomplete"
    assert "Table 9 rationale" in status["message"]
    evidence["table9_review_summary"] = "The reviewer documents the assay designs and resolves the earlier disagreement."
    status = manual_criterion_statuses([], [item], context)[0]
    assert status["status"] == "ready"
    assert status["suggested_strength"] == "Strong"


def test_functional_review_distinguishes_an_existing_withheld_code_from_no_record():
    result = run_javascript(PHASE2_RECOMMENDATION + """
model.result.table9_audit = {reviewed: true, applies: false, reason: 'Calibrated assays disagree'};
model.loadPhase2Evidence = () => Promise.resolve();
model.loadFanconiEvidence = () => Promise.resolve();
model.prefillManualReviewFromResult();
const form = model.manualItems.find(item => item.code === 'BS3');
process.stdout.write(JSON.stringify({status: form.evidence.table9_lookup_status,
    summary: form.evidence.table9_source_summary, enabled: form.enabled}));
""")
    assert result == {"status": "reviewed_no_code", "summary": "Calibrated assays disagree", "enabled": False}


def test_the_apply_button_requires_an_assessment_of_the_table9_disagreement():
    result = run_javascript(PHASE2_RECOMMENDATION + """
model.result.table9_audit = {reviewed: true, applies: false, reason: 'Calibrated assays disagree'};
model.manualAssessor = 'Reviewer';
candidate.calibrationChoice = calibration.source_id;
candidate.assayScope = 'combined_mrna_protein';
candidate.assayConfirmed = true;
candidate.calibrationConfirmed = true;
const before = model.phase2ReviewReady(candidate);
candidate.table9ReviewSummary = 'Reviewed assay differences and resolved the disagreement.';
const after = model.phase2ReviewReady(candidate);
process.stdout.write(JSON.stringify({before, after}));
""")
    assert result == {"before": False, "after": True}
