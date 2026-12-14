"""Reference-derived consequences of exact DNA duplications."""

import pytest

from backend.services import ClassificationCommand, EvidenceOrchestrationService, VariantPreparationError
from backend.variant_processing.reference_validation import verified_duplication_reference
from backend.variant_processing.variant_input import normalize_variant_input
from tests.dag_test_support import classify_with_dag


@pytest.mark.parametrize(
    ("gene", "notation", "protein", "length"),
    [
        ("BRCA1", "c.5468-10_5521dup", "p.(Ser1841ThrfsTer10)", "64"),
        ("BRCA1", "c.5468-11_5521dup", "p.(Ser1841IlefsTer15)", "65"),
        ("BRCA2", "c.8954-10_8990dup", "p.(Leu2999LysfsTer5)", "47"),
    ],
)
def test_boundary_duplication_derives_protein_from_verified_insertion(gene, notation, protein, length):
    normalized, variant = EvidenceOrchestrationService.prepare(ClassificationCommand(gene, notation))

    assert variant.variant_type == "frameshift"
    assert variant.p_notation == protein
    assert variant.c_notation == notation
    assert normalized.consequence_status == "sequence_derived"
    assert normalized.normalization_provenance["duplicated_reference_bases"] == length
    assert normalized.normalization_provenance["duplication_reference_validation"] == "exact_local_interval"
    assert normalized.protein_consequence_explanation == ""


def test_duplication_ending_in_an_intron_preserves_unknown_protein():
    normalized, variant = EvidenceOrchestrationService.prepare(
        ClassificationCommand("BRCA1", "c.5430_5467+10dup")
    )
    assert variant.variant_type == "duplication"
    assert variant.p_notation == "p.?"
    assert "duplication_coding_insertion" not in normalized.normalization_provenance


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


def test_boundary_duplication_requires_equivalence_in_both_assemblies(monkeypatch):
    from backend.variant_processing import reference_validation

    maps = reference_validation._grch38_indel_base_maps()
    monkeypatch.setattr(reference_validation, "_grch38_indel_base_maps", lambda: {
        key: value for key, value in maps.items() if key != ("BRCA1", "GRCh37")
    })
    reference_validation.verified_duplication_reference.cache_clear()
    try:
        normalized = normalize_variant_input("BRCA1", "c.5468-10_5521dup")
        assert normalized.p_notation == "p.?"
    finally:
        reference_validation.verified_duplication_reference.cache_clear()


def test_source_frameshift_abbreviation_matches_the_sequence_derived_consequence():
    normalized = normalize_variant_input("BRCA1", "c.5468-10_5521dup", p_notation="p.Ser1841fs")
    assert normalized.p_notation == "p.(Ser1841ThrfsTer10)"


def test_incompatible_supplied_protein_is_rejected():
    with pytest.raises(ValueError, match="Protein consequence mismatch"):
        normalize_variant_input("BRCA1", "c.5468-10_5521dup", p_notation="p.Ser1841IlefsTer15")


@pytest.mark.parametrize(
    ("notation", "expected_class", "points"),
    [("c.5468-10_5521dup", 5, 12), ("c.5468-11_5521dup", 3, 0), ("c.5468-9_5521dup", 3, 0)],
)
def test_sequence_derived_duplication_uses_existing_ptc_boundary_rules(notation, expected_class, points):
    _, variant = EvidenceOrchestrationService.prepare(ClassificationCommand("BRCA1", notation))
    result = classify_with_dag(
        gene=variant.gene, variant_type=variant.variant_type,
        p_notation=variant.p_notation, c_notation=variant.c_notation,
    )
    assert result["predicted_class"] == expected_class
    assert result["total_points"] == points
    if points:
        assert result["criteria"]["PVS1"]["points"] == 8
        assert result["criteria"]["PVS1"]["requires_rna"] is False
        assert result["criteria"]["PM5_PTC"]["points"] == 4
    else:
        assert not {"PVS1", "PM5_PTC"}.intersection(result["criteria"])


@pytest.mark.parametrize("spliceai", [None, 0.01, 0.8])
def test_unknown_protein_does_not_gain_ptc_or_benign_bioinformatic_codes(spliceai):
    result = classify_with_dag(
        gene="BRCA1", variant_type="duplication", p_notation="p.?",
        c_notation="c.5430_5467+10dup", spliceai_score=spliceai,
        bayesdel_score=-1.0,
    )
    assert result["predicted_class"] == 3
    assert not {"PVS1", "PVS1_RNA", "PM5_PTC", "BP1", "BP4", "BP7"}.intersection(result["criteria"])
    review = result["rna_review"]
    assert review["recommended"] is True
    assert review["review_basis"] in {"variant_context", "prediction"}
    assert review["manual_review_prefill"] == {}
