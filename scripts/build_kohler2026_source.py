"""Prepare the Kohler 2026 source profile and lossless Table S2 cell export."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil

from openpyxl import load_workbook


DOI = "10.1186/s13073-026-01842-4"
BASE = "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-026-01842-4/MediaObjects/"
SOURCES = {
    "supplementary.xlsx": ("13073_2026_1842_MOESM2_ESM.xlsx",
                           "16f353b5af251cff38cd21cf4c6f034e06371b1021ca1645900c8d1ae9379efe"),
    "supplementary_methods.docx": ("13073_2026_1842_MOESM1_ESM.docx",
                                  "7b5958a53e9f6ccb5601ee514b73e2aca4dd4b567b507304853b1192fbd5c276"),
}
COLUMNS = (
    "chrom", "position", "annotation", "hgvs_nt", "hgvs_pro", "event_type", "assignment",
    "pvs1", "pm1", "pm5", "pp1", "pm3_bp2", "pp3_bp4", "ps3_rna", "ps4_cc", "ba1_bs1",
    "bp2", "bp5", "source_total_points", "source_final_class", "huang_score", "huang_ci_lower",
    "huang_ci_upper", "huang_probability", "huang_category", "sahu_score", "sahu_probability",
    "sahu_category", "hdr_score", "hdr_ci_lower", "hdr_ci_upper", "hdr_category",
)


def build(source_dir: Path, destination: Path):
    originals = {}
    for name, (_, expected) in SOURCES.items():
        content = (source_dir / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"The pinned original differs: {name}")
        originals[name] = content
    book = load_workbook(source_dir / "supplementary.xlsx", read_only=True, data_only=True)
    try:
        sheet = book["Sheet1"]
        rows = [(number, values) for number, values in enumerate(sheet.iter_rows(values_only=True), 1)
                if isinstance(values[3], str) and values[3].startswith("c.")]
        if len(rows) != 981 or [row[0] for row in rows] != list(range(4, 985)):
            raise ValueError("Table S2 row layout differs from the pinned source")
    finally:
        book.close()
    destination.mkdir(parents=True, exist_ok=True)
    for name in originals:
        if (source_dir / name).resolve() != (destination / name).resolve():
            shutil.copyfile(source_dir / name, destination / name)
    with (destination / "table_s2.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("source_row", *COLUMNS))
        writer.writerows((number, *("" if value is None else value for value in values))
                         for number, values in rows)
    url = f"https://doi.org/{DOI}"
    metadata = {
        "dataset": {"source": "publication", "dataset_id": f"doi:{DOI}:TableS2", "source_url": url,
            "title": "Kohler et al. 2026: clinical reanalysis of BRCA2 MAVE results (Table S2)",
            "genes": ["BRCA2"], "evidence_type": "functional_assay", "license_id": "CC-BY-4.0",
            "published": True, "source_revision": "accepted-manuscript-2026-12-03",
            "expected_rows": 981, "references": [url]},
        "retrieved": "2026-12-10",
        "attribution": "Kohler K, Weyandt JD, Young C et al. Genome Medicine (2026). "
                       f"doi:{DOI}. CC BY 4.0, https://creativecommons.org/licenses/by/4.0/.",
        "transformations": "Original files unchanged. Table S2 cells exported to CSV with stable column names "
                           "and original worksheet row numbers. Interpretations and mapping are stored separately.",
        "resources": [{"path": name, "source_uri": BASE + remote, "sha256": digest,
                       "suffix": Path(name).suffix} for name, (remote, digest) in SOURCES.items()],
        "column_map": {name: index + 1 for index, name in enumerate(COLUMNS)},
        "calibration": {
            "input_kind": "reported_assignment", "source_id": f"doi:{DOI}:TableS1-FigureS1",
            "source_index": 0, "title": "Kohler 2026 published functional evidence framework",
            "primary": True, "private": False, "research_use_only": False,
            "controls_count": 392, "ranges": [],
            "origin": {"kind": "publication", "doi": DOI, "locators": ["Table S1", "Figure S1",
                        "Supplementary Methods"], "framework": "Ambry modified ACMG/AMP"},
            "validation": {"pathogenic_controls": 138, "benign_controls": 254,
                "combined_odds_path": {"abnormal": 165.65, "normal": 0.02},
                "scope": "Combined calibration reported in Table S1; not separate per-assay estimates.",
                "single_assay_excluded_cds_interval": [9502, 9648]},
            "limitations": ["Validation controls come from one clinical laboratory. Prior classifications "
                             "may include functional and computational evidence.",
                             "Publication framework differs from ENIGMA; assess applicability in this review.",
                             "Source BS3 uses -3 points; ARIANE computes ENIGMA points separately."],
            "sources": {kind: [url] for kind in ("methodSources", "thresholdSources", "evidenceSources")},
        },
        "source_notes": ["The public Table S2 contains 981 rows, including repeated variants. "
                         "It is not the complete 1,430-variant clinical series.",
                         "Clinical classes and other source codes remain source context; they are not ENIGMA assignments.",
                         "BRCA2 c.7964A>G is discussed in the article but is absent from Table S2."],
    }
    (destination / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    build(args.source_dir, args.destination)
