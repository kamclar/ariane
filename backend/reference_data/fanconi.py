"""Reported Fanconi anemia cases in ENIGMA supplementary tables."""

from functools import lru_cache
import re

from backend.reference_data.enigma_rules import reference_table


@lru_cache(maxsize=2)
def load_fanconi_cases(gene: str) -> dict:
    number = {"BRCA1": 10, "BRCA2": 9}[gene]
    table = reference_table(f"supplementary-table-{number}")
    rows = table["sections"][0]["rows"]
    if rows[1][:4] != ["HGVS Allele #1", "HGVS Protein", "HGVS Allele #2", "HGVS Protein"]:
        raise RuntimeError("The ENIGMA Fanconi anemia table columns changed")
    cases = []
    for row_number, row in enumerate(rows[2:], 3):
        if not all(isinstance(row[index], str) and row[index].strip().startswith("c.") for index in (0, 2)):
            raise RuntimeError(f"Invalid Fanconi anemia alleles at {table['id']} row {row_number}")
        pmids = list(dict.fromkeys(re.findall(r"\d{7,8}", str(row[13] or ""))))
        cases.append({
            "case_id": f"{table['id']}:{row_number}", "source_row": row_number,
            "alleles": [{"c_notation": row[start].strip(), "p_notation": row[start + 1],
                         "reported_classification": row[class_index], "classification_rationale": row[class_index + 1]}
                        for start, class_index in ((0, 5), (2, 8))],
            "publication": row[12], "references": [f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" for pmid in pmids],
            "reported_patient_id": str(row[14]) if row[14] is not None else "Not reported",
            "clinical_features": row[16], "cancer_diagnosis": row[17], "outcome": row[18],
        })
    return {"gene": gene, "table_id": table["id"], "title": table["title"],
            "source": table["source"], "cases": cases}
