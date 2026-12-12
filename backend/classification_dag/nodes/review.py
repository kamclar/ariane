"""Manual-review triage DAG nodes."""

from __future__ import annotations

from dataclasses import dataclass

from backend.classification_dag.types import NodeResult
from backend.review.initiation_review import evaluate_initiation_review
from backend.review.protein_ps1_review import evaluate_protein_ps1_review
from backend.review.rna_review import evaluate_rna_review
from backend.review.splice_ps1_review import evaluate_splice_ps1_review


@dataclass(frozen=True)
class ReviewTriageNode:
    id: str = "review.manual_triage"
    version: str = "2"
    requires: frozenset[str] = frozenset(
        {"classification_inputs", "retained_evidence", "classification_without_reviews", "table9_evidence"}
    )
    provides: frozenset[str] = frozenset({"unvalidated_classification_result"})

    def evaluate(self, context, inputs) -> NodeResult:
        ci = inputs["classification_inputs"]
        retained = inputs["retained_evidence"]
        result = dict(inputs["classification_without_reviews"])
        if retained.metadata.get("ba1_terminal"):
            return NodeResult.succeeded({"unvalidated_classification_result": result})
        result["rna_review"] = evaluate_rna_review(
            gene=ci.gene,
            variant_type=ci.variant_type,
            spliceai_score=ci.spliceai_score,
            c_notation=ci.c_notation,
            pvs1_result=retained.metadata["pvs1"],
            pvs1_rna_result=retained.metadata["pvs1_rna"],
            criteria=result["criteria"],
            table9_result=inputs["table9_evidence"].value or {},
        )
        result["splice_ps1_review"] = evaluate_splice_ps1_review(
            gene=ci.gene,
            variant_type=ci.variant_type,
            spliceai_score=ci.spliceai_score,
            ps1_result=retained.metadata["ps1"],
        )
        result["protein_ps1_review"] = evaluate_protein_ps1_review(
            retained.metadata["ps1"],
            gene=ci.gene,
        )
        result["initiation_review"] = evaluate_initiation_review(
            gene=ci.gene,
            variant_type=ci.variant_type,
            c_notation=ci.c_notation,
            p_notation=ci.p_notation,
            reference_transcript=ci.reference_transcript,
        )
        return NodeResult.succeeded({"unvalidated_classification_result": result})
