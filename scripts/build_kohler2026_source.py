"""Prepare the Kohler 2026 source profile and lossless Table S2 cell export."""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil

DOI = "10.1186/s13073-026-01842-4"
TABLE_PROFILE = Path(__file__).resolve().parents[1] / "data/phase2/kohler2026/table_profile.json"
BASE = "https://static-content.springer.com/esm/art%3A10.1186%2Fs13073-026-01842-4/MediaObjects/"
SOURCES = {
    "supplementary.xlsx": ("13073_2026_1842_MOESM2_ESM.xlsx",
                           "16f353b5af251cff38cd21cf4c6f034e06371b1021ca1645900c8d1ae9379efe"),
    "supplementary_methods.docx": ("13073_2026_1842_MOESM1_ESM.docx",
                                  "7b5958a53e9f6ccb5601ee514b73e2aca4dd4b567b507304853b1192fbd5c276"),
}


def build(source_dir: Path, destination: Path, *, table_profile: Path = TABLE_PROFILE):
    from litevidence.ingestion.readers import TableProfile, read_json_object, read_table

    profile = TableProfile.model_validate(read_json_object(table_profile.read_bytes()))
    originals = {}
    for name, (_, expected) in SOURCES.items():
        content = (source_dir / name).read_bytes()
        if hashlib.sha256(content).hexdigest() != expected:
            raise ValueError(f"The pinned original differs: {name}")
        originals[name] = content
    table = read_table(originals["supplementary.xlsx"], profile)
    rows = [row for row in table.rows if isinstance(row.values["hgvs_nt"], str)
            and row.values["hgvs_nt"].startswith("c.")]
    if len(rows) != 981 or [row.number for row in rows] != list(range(4, 985)):
        raise ValueError("Table S2 row layout differs from the pinned source")
    destination.mkdir(parents=True, exist_ok=True)
    for name in originals:
        if (source_dir / name).resolve() != (destination / name).resolve():
            shutil.copyfile(source_dir / name, destination / name)
    if table_profile.resolve() != (destination / "table_profile.json").resolve():
        shutil.copyfile(table_profile, destination / "table_profile.json")
    with (destination / "table_s2.csv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("source_row", *table.columns))
        writer.writerows((row.number, *("" if value is None else value for value in row.values.values()))
                         for row in rows)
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
        "column_map": profile.columns,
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
    parser.add_argument("--table-profile", type=Path, default=TABLE_PROFILE)
    args = parser.parse_args()
    build(args.source_dir, args.destination, table_profile=args.table_profile)
