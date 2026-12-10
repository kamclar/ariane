"""Variant-specific clinical context for PM3 review."""

from copy import deepcopy
from functools import lru_cache

from backend.reference_data.fanconi import load_fanconi_cases
from backend.variant_processing.hgvs import protein_notations_compatible
from backend.variant_processing.hgvs_engine import derive_protein_consequence


@lru_cache(maxsize=2)
def _case_index(gene: str) -> dict:
    source = load_fanconi_cases(gene)
    index: dict[str, list[dict]] = {}
    for case in source["cases"]:
        seen = set()
        for position, allele in enumerate(case["alleles"]):
            try:
                consequence = derive_protein_consequence(gene, allele["c_notation"])
            except ValueError as exc:
                raise RuntimeError(f"Cannot normalize {gene} {allele['c_notation']} in {case['case_id']}") from exc
            canonical = consequence.canonical_c_notation
            if canonical in seen:
                continue
            seen.add(canonical)
            entry = {**{key: value for key, value in case.items() if key != "alleles"},
                     "assessed_allele": allele, "other_allele": case["alleles"][1 - position],
                     "protein_annotation_agrees": protein_notations_compatible(allele["p_notation"], consequence.p_notation)}
            index.setdefault(canonical, []).append(entry)
    return {"source": source, "index": index}


def fanconi_review(gene: str, c_notation: str, p_notation: str) -> dict:
    consequence = derive_protein_consequence(gene, c_notation)
    if not protein_notations_compatible(p_notation, consequence.p_notation):
        raise ValueError("The assessed protein consequence differs from the reference transcript")
    indexed = _case_index(gene)
    source = indexed["source"]
    cases = deepcopy(indexed["index"].get(consequence.canonical_c_notation, []))
    references = list(dict.fromkeys([source["source"]["official_url"],
                                    *(ref for case in cases for ref in case["references"])]))
    notes = []
    for case in cases:
        other = case["other_allele"]
        notes.append(
            f"{source['title']}, row {case['source_row']}; patient {case['reported_patient_id']}; "
            f"{case['publication']}. Other allele: {other['c_notation']} {other['p_notation']}; "
            f"classification reported in table: {other['reported_classification']}. "
            f"Clinical features: {case['clinical_features'] or 'Not reported'}. "
            f"Cancer diagnosis: {case['cancer_diagnosis'] or 'Not reported'}. "
            f"Outcome: {case['outcome'] or 'Not reported'}."
        )
    return {
        "status": "ready", "variant_context": {"gene": gene, "c_notation": consequence.canonical_c_notation,
            "p_notation": consequence.p_notation, "transcript": consequence.transcript},
        "table_id": source["table_id"], "source": deepcopy(source["source"]), "cases": cases,
        "manual_criterion": {"code": "PM3", "enabled": False,
            "evidence": {"evidence_points": None, "cooccurring_variant_classification_basis": "not_assessed",
                "vua_benign_population_review": "not_assessed",
                "fanconi_source": {"table_id": source["table_id"], "source_sha256": source["source"]["sha256"],
                                   "cases": cases}},
            "notes": "\n\n".join(notes), "references": references},
    }
