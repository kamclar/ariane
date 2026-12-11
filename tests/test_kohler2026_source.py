import hashlib
import json
import os
from pathlib import Path
import uuid

import pytest

from backend.services import literature_evidence_service as service
from scripts.build_kohler2026_source import build


DIRECTORY = Path(__file__).resolve().parents[1] / "data/phase2/kohler2026"


def test_published_source_files_are_pinned():
    release = json.loads((DIRECTORY.parent / "release.json").read_bytes())["additional_sources"][0]
    for item in [release["metadata"], release["scores"], *release["resources"], *release["build_inputs"]]:
        assert hashlib.sha256((DIRECTORY.parent / item["path"]).read_bytes()).hexdigest() == item["sha256"]


def test_published_table_export_with_shared_reader_matches_every_original_cell(tmp_path):
    pytest.importorskip("litevidence.ingestion.readers")
    build(DIRECTORY, tmp_path)
    for name in ("metadata.json", "table_s2.csv", "table_profile.json",
                 "supplementary.xlsx", "supplementary_methods.docx"):
        assert (DIRECTORY / name).read_bytes() == (tmp_path / name).read_bytes()


def test_publication_mapping_verifies_coordinates_and_one_letter_protein_descriptions():
    pytest.importorskip("litevidence")
    normalize = service.publication_normalizer("BRCA2")
    result = normalize("c.7436A>G", "p.D2479G", "chr13:32356428:A>G")
    assert result.sequence_verified and result.protein_agrees
    assert result.p_notation == "p.(Asp2479Gly)"
    with pytest.raises(ValueError, match="coordinates disagree"):
        normalize("c.8960T>G", "p.A2780D", "chr13:32370409:C>A")
    assert not normalize("c.7436A>G", "p.D2479A", "chr13:32356428:A>G").protein_agrees


def test_exon26_exclusion_matches_the_pinned_transcript_alignment():
    from backend.variant_processing.hgvs_provider import load_panel_provider

    provider = load_panel_provider().data_provider
    identity = provider.get_tx_identity_info("NM_000059.4")
    exons = provider.get_tx_exons("NM_000059.4", "NC_000013.11", "splign")
    exon = sorted(exons, key=lambda item: item["ord"])[25]
    interval = [exon["tx_start_i"] - identity["cds_start_i"] + 1,
                exon["tx_end_i"] - identity["cds_start_i"]]
    metadata = json.loads((DIRECTORY / "metadata.json").read_bytes())
    assert interval == metadata["calibration"]["validation"]["single_assay_excluded_cds_interval"] == [9502, 9648]


def test_full_publication_import_preserves_sources_and_prefill_through_http(tmp_path, monkeypatch):
    psycopg = pytest.importorskip("psycopg")
    source = pytest.importorskip("litevidence.sources.kohler2026")
    from psycopg import sql
    from psycopg.conninfo import make_conninfo
    from litevidence.errors import CatalogueUnavailable
    from litevidence.persistence.postgres import PostgresCatalogue
    from litevidence.service import EvidenceCatalogue
    from backend.contracts.source_evidence import validate_source_prefill
    from tests.test_phase2_evidence import client

    conninfo = os.environ.get("LITEVIDENCE_TEST_DSN")
    if not conninfo:
        pytest.skip("LITEVIDENCE_TEST_DSN is required")
    name = "phase2_publication_" + uuid.uuid4().hex
    with psycopg.connect(conninfo, autocommit=True) as connection:
        connection.execute(sql.SQL("CREATE DATABASE {}").format(sql.Identifier(name)))
    database = make_conninfo(conninfo, dbname=name)
    monkeypatch.setenv("ARIANE_PHASE2_DATABASE_URL", database)
    monkeypatch.setenv("ARIANE_PHASE2_SNAPSHOT_DIR", str(tmp_path / "snapshots"))
    try:
        metadata, scores = (DIRECTORY / "metadata.json").read_bytes(), (DIRECTORY / "table_s2.csv").read_bytes()
        batch = source.prepare_import(metadata, scores, service.reference_transcript("BRCA2"),
                                      service.publication_normalizer("BRCA2"))
        assert len(batch["measurements"]) == 971
        assert sum(len(item["source_rows"]) for item in batch["measurements"]) == 981
        assert sum(item["status"] == "exact_dna" for item in batch["mappings"]) == 969
        assert sum(item["status"] == "unmapped" for item in batch["mappings"]) == 2
        exact = {item["source_id"] for item in batch["mappings"] if item["status"] == "exact_dna"}
        assert {code: sum(item["source_id"] in exact and item["reported_criterion"] == code
                          for item in batch["measurements"]) for code in ("PS3", "BS3")} == {"PS3": 30, "BS3": 524}
        resources = {item["sha256"]: (DIRECTORY / item["path"]).read_bytes() for item in batch["source_resources"]}
        store = PostgresCatalogue(database, tmp_path / "snapshots")
        store.migrate()
        with pytest.raises(ValueError, match="resource is missing"):
            store.save_import(batch, metadata, scores)
        store.save_import(batch, metadata, scores, resources=resources)
        store.save_import(batch, metadata, scores, resources=resources)
        browser = client()
        context = {"gene": "BRCA2", "c_notation": "c.9372C>A", "p_notation": "p.(Asn3124Lys)"}
        view = browser.post("/ui-api/phase2-evidence/query", json=context).json()
        candidate, = view["candidates"]
        assert candidate["review_defaults"]["study_label"] == "Kohler et al. (2026)"
        assert candidate["measurement"]["source_rows"] == [886]
        assert candidate["calibrations"][0]["matching_results"][0]["reported_criterion"] == "PS3"
        assert "matching_ranges" not in candidate["calibrations"][0]
        response = browser.post("/ui-api/phase2-evidence/prepare", json={
            "baseline": view["baseline"], "candidate_key": candidate["selection"]["key"]})
        assert response.status_code == 200, response.text
        prefill = response.json()
        assert prefill["source_measurement"]["raw_records"][0]["source_row"] == "886"
        assert any(item["locator"] == {"sheet": "Sheet1", "rows": [886], "columns": ["D:G", "U:AF"]}
                   for item in prefill["field_sources"])
        assert all(item["input_ref"] in prefill["input_refs"] for item in prefill["field_sources"])
        assert all(not item["enabled"] and not item["evidence"]["curated_strength"]
                   for item in prefill["manual_criteria"])
        validate_source_prefill({"phase2_source": {"snapshot": prefill, "snapshot_json": response.text,
            "calibration_id": prefill["calibration_options"][0]["source_id"]}}, context)
        conflict = browser.post("/ui-api/phase2-evidence/query", json={"gene": "BRCA2", "c_notation": "c.8851G>C"}).json()
        assert conflict["candidates"][0]["calibrations"][0]["matching_results"] == []
        assert any("Repeated" in issue for issue in conflict["candidates"][0]["measurement"]["issues"])
        next(store.snapshot_dir.rglob("*.xlsx")).write_bytes(b"corrupt")
        with pytest.raises(CatalogueUnavailable, match="hash"):
            EvidenceCatalogue(store).prepare_prefill(view["baseline"], candidate["selection"]["key"])
        assert store.get_prefill(prefill["payload_sha256"]) == prefill
    finally:
        with psycopg.connect(conninfo, autocommit=True) as connection:
            connection.execute(sql.SQL("DROP DATABASE {} WITH (FORCE)").format(sql.Identifier(name)))
