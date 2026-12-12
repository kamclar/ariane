"""Export published BRCA2 functional results with their worksheet locations."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil

DOI = "10.1038/s41586-024-08388-8"
DIRECTORY = Path(__file__).resolve().parents[1] / "data/phase2/huang2025"
WORKBOOK_SHA256 = "020f3d7acc04357410c0217447bbfcbc5bd3562e7aead39ae5726d16e8da61c0"
WORKBOOK_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-024-08388-8/MediaObjects/41586_2024_8388_MOESM3_ESM.xlsx"
ARTICLE_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC11821525/fullTextXML"


def build(workbook: Path, article: Path, destination: Path, *, table_profile=DIRECTORY / "table_profile.json"):
    from litevidence.ingestion.readers import read_json_object, read_table

    content = workbook.read_bytes()
    if hashlib.sha256(content).hexdigest() != WORKBOOK_SHA256:
        raise ValueError("The pinned supplementary workbook differs")
    profile = read_json_object(table_profile.read_bytes())
    tables = {
        name: [row for row in read_table(content, profile[name]).rows
               if str(row.values.get("hgvs_nt", "")).startswith("c.")]
        for name in ("functional", "context")
    }
    def allele_key(row):
        return tuple(row.values[name] for name in ("position", "ref", "alt", "hgvs_nt"))
    context = {allele_key(row): row for row in tables["context"]}
    if len(context) != len(tables["context"]) or len(tables["functional"]) != 6959:
        raise ValueError("The published allele count or identity is unexpected")
    rows = []
    for row in tables["functional"]:
        other = context.get(allele_key(row))
        if other is None or any(row.values[name] != other.values[name] for name in ("model_score", "category")):
            raise ValueError("Tables S3 and S8 disagree on allele, score or category")
        rows.append({**row.values, **other.values, "source_row": row.number, "context_row": other.number})
    protection = read_table(content, profile["protection_edits"])
    protected_codons = sorted({int(value) for row in protection.rows
        for value in re.findall(r"\d{4}", str(row.values["codons"] or ""))})
    if not protected_codons:
        raise ValueError("Protection edit positions are missing")
    destination.mkdir(parents=True, exist_ok=True)
    for source, name in [(workbook, "supplementary.xlsx"), (article, "article.xml"),
                         (table_profile, "table_profile.json")]:
        if source.resolve() != (destination / name).resolve():
            shutil.copyfile(source, destination / name)
    with (destination / "table_s3_s8.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    url = f"https://doi.org/{DOI}"
    metadata = {
        "dataset": {"source": "publication", "dataset_id": f"doi:{DOI}:TableS3-S8", "source_url": url,
            "title": "Huang et al. 2025: BRCA2 saturation genome editing (Tables S3 and S8)",
            "genes": ["BRCA2"], "evidence_type": "functional_assay", "license_id": "CC-BY-4.0",
            "published": True, "source_revision": "published-2025", "expected_rows": 6959,
            "references": ["https://pubmed.ncbi.nlm.nih.gov/39779857/", url]},
        "retrieved": "2026-12-12",
        "attribution": "Huang H, Hu C, Na J et al. Functional evaluation and clinical classification "
                       f"of BRCA2 variants. Nature (2025). doi:{DOI}. CC BY 4.0.",
        "transformations": "Original workbook and article XML unchanged. Selected source cells from Tables S3 "
                           "and S8 are joined by exact allele and cDNA notation, with original row locations.",
        "resources": [{"path": name, "source_uri": uri,
                       "sha256": hashlib.sha256((destination / name).read_bytes()).hexdigest(),
                       "suffix": Path(name).suffix}
                      for name, uri in [("supplementary.xlsx", WORKBOOK_URL), ("article.xml", ARTICLE_URL)]],
        "protected_codons": protected_codons,
        "experimental_unit": {"kind": "saturation_genome_editing", "source_id": f"doi:{DOI}",
            "original_experiments": {"Huang 2025": f"doi:{DOI}"},
            "method": "Saturation genome editing in HAP1 cells with viability measurements. "
                      "The same experiment is also represented in MaveDB and the Kohler reanalysis.",
            "result_locators": [
                {"sheet": "Table S3", "row_field": "source_row", "columns": ["J:K", "Q:V"]},
                {"sheet": "Table S8", "row_field": "context_row", "columns": ["O:P", "Z:AF", "AK", "AU"]}],
            "calibration_source_uri": ARTICLE_URL,
            "calibration_locators": ["Results: Functional analysis", "Results: Clinical classification", "Methods"]},
        "calibration": {
            "input_kind": "reported_assignment", "source_id": f"doi:{DOI}:VarCall-TableS3-S8",
            "source_index": 0, "title": "Huang 2025 published VarCall functional assignment",
            "primary": True, "private": False, "research_use_only": False,
            "ranges": [], "origin": {"kind": "publication", "doi": DOI,
                "locators": ["Table S3", "Table S8", "VarCall model"], "framework": "BRCA1/2 VCEP v1.1"},
            "validation": {"prior_pathogenicity": 0.2, "reported_points": {"PS3": 4, "BS3": -4},
                "scope": "Published functional categories and explicit MAVE PS3/BS3 columns. "
                         "Current ENIGMA applicability requires review."},
            "limitations": ["Model scores and raw fold-change scores use different scales.",
                "The publication's total points and clinical class use v1.1 and are retained as source context.",
                "Review protection edits, regional calibration and independence from other RNA/functional evidence.",
                "The same Huang experiment occurs in MaveDB and the Kohler reanalysis; count it once."],
            "sources": {kind: [url] for kind in ("methodSources", "thresholdSources", "evidenceSources")},
        },
    }
    (destination / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n")
    return metadata


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("workbook", type=Path)
    parser.add_argument("article", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    metadata = build(args.workbook, args.article, args.destination)
    print(json.dumps({"dataset_id": metadata["dataset"]["dataset_id"],
                      "source_rows": metadata["dataset"]["expected_rows"]}))
