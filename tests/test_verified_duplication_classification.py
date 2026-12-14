"""Exact DNA duplications can be assessed without inventing a protein effect."""

import pytest

from backend.services import ClassificationCommand, EvidenceOrchestrationService, VariantPreparationError
from backend.variant_processing.reference_validation import verified_duplication_reference
from backend.variant_processing.variant_input import normalize_variant_input
from tests.dag_test_support import classify_with_dag


@pytest.mark.parametrize("notation", ["c.5468-10_5521dup", "c.5430_5467+10dup"])
def test_boundary_duplication_uses_verified_dna_and_preserves_unknown_protein(notation):
    normalized, variant = EvidenceOrchestrationService.prepare(ClassificationCommand("BRCA1", notation))

    assert variant.variant_type == "duplication"
    assert variant.p_notation == "p.?"
    assert normalized.normalization_provenance["duplication_reference_validation"] == "exact_local_interval"
    assert normalized.normalization_provenance["duplication_grch37"].startswith("17:")
    assert normalized.normalization_provenance["duplication_grch38"].startswith("17:")
    assert "DNA interval is verified" in normalized.protein_consequence_explanation


@pytest.mark.parametrize("notation", ["c.5468-100_5521dup", "c.5468-10_5525+10dup"])
def test_unmapped_boundary_duplication_still_requires_input_resolution(notation):
    assert verified_duplication_reference("BRCA1", notation) == {}
    with pytest.raises(VariantPreparationError) as error:
        EvidenceOrchestrationService.prepare(ClassificationCommand("BRCA1", notation))
    assert error.value.code == "protein_consequence_unresolved"


def test_complete_duplication_reference_sequence_agrees_with_original_interval():
    context = verified_duplication_reference("BRCA1", "c.5468-10_5521dup")
    assert context["duplicated_reference_bases"] == "64"
    assert context["duplication_grch38"] == (
        "17:43045748:C>CTGTCCAACACCCACTCTCGGGTCACCACAGGTGCCTCACACATCTGCCCAATTGCTGGAGACAG"
    )


def test_supplied_protein_does_not_override_an_unverified_consequence():
    with pytest.raises(ValueError, match="Protein consequence cannot be verified"):
        normalize_variant_input("BRCA1", "c.5468-10_5521dup", p_notation="p.Ser1841fs")


@pytest.mark.parametrize("spliceai", [None, 0.01, 0.8])
def test_unknown_protein_does_not_gain_ptc_or_benign_bioinformatic_codes(spliceai):
    result = classify_with_dag(
        gene="BRCA1", variant_type="duplication", p_notation="p.?",
        c_notation="c.5468-10_5521dup", spliceai_score=spliceai,
        bayesdel_score=-1.0,
    )
    assert result["predicted_class"] == 3
    assert not {"PVS1", "PVS1_RNA", "PM5_PTC", "BP1", "BP4", "BP7"}.intersection(result["criteria"])
    review = result["rna_review"]
    assert review["recommended"] is True
    assert review["review_basis"] in {"variant_context", "prediction"}
    assert review["manual_review_prefill"] == {}
