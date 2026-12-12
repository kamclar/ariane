from copy import deepcopy
import hashlib
import json
import os
from pathlib import Path
import uuid

import pytest

from backend.services import literature_evidence_service as service
from scripts.build_huang2025_source import build

DIRECTORY = Path(__file__).resolve().parents[1] / 'data/phase2/huang2025'


def test_published_huang_files_and_build_inputs_match_the_release():
    release = json.loads((DIRECTORY.parent / 'release.json').read_bytes())
    source, = [item for item in release['additional_sources'] if item['dataset_id'].endswith(':TableS3-S8')]
    for item in [source['metadata'], source['scores'], *source['resources'], *source['build_inputs']]:
        assert hashlib.sha256((DIRECTORY.parent / item['path']).read_bytes()).hexdigest() == item['sha256']


def test_source_export_preserves_original_cells_and_allele_joins(tmp_path):
    pytest.importorskip('litevidence.ingestion.readers')
    build(DIRECTORY / 'supplementary.xlsx', DIRECTORY / 'article.xml', tmp_path)
    for name in ['metadata.json', 'table_s3_s8.csv', 'supplementary.xlsx', 'article.xml', 'table_profile.json']:
        assert (DIRECTORY / name).read_bytes() == (tmp_path / name).read_bytes()


def test_huang_import_reaches_the_form_and_uses_current_enigma_points(tmp_path, monkeypatch):
    psycopg = pytest.importorskip('psycopg')
    source = pytest.importorskip('litevidence.sources.huang2025')
    from psycopg import sql
    from psycopg.conninfo import make_conninfo
    from litevidence.persistence.postgres import PostgresCatalogue
    from backend.contracts.review import ManualEvidenceRequest
    from backend.services.manual_evidence_service import ManualEvidenceService
    from tests.test_phase2_evidence import client

    conninfo = os.environ.get('LITEVIDENCE_TEST_DSN')
    if not conninfo:
        pytest.skip('LITEVIDENCE_TEST_DSN is required')
    name = 'phase2_huang_' + uuid.uuid4().hex
    with psycopg.connect(conninfo, autocommit=True) as connection:
        connection.execute(sql.SQL('CREATE DATABASE {}').format(sql.Identifier(name)))
    database = make_conninfo(conninfo, dbname=name)
    monkeypatch.setenv('ARIANE_PHASE2_DATABASE_URL', database)
    monkeypatch.setenv('ARIANE_PHASE2_SNAPSHOT_DIR', str(tmp_path / 'snapshots'))
    try:
        metadata, scores = (DIRECTORY / 'metadata.json').read_bytes(), (DIRECTORY / 'table_s3_s8.csv').read_bytes()
        batch = source.prepare_import(metadata, scores, service.reference_transcript('BRCA2'),
                                      service.publication_normalizer('BRCA2'))
        assert len(batch['measurements']) == len(batch['mappings']) == 6959
        assert all(item['status'] == 'exact_dna' for item in batch['mappings'])
        resources = {item['sha256']: (DIRECTORY / item['path']).read_bytes() for item in batch['source_resources']}
        store = PostgresCatalogue(database, tmp_path / 'snapshots')
        store.migrate()
        store.save_import(batch, metadata, scores, resources=resources)
        browser = client()
        context = {'gene': 'BRCA2', 'c_notation': 'c.7988A>G', 'p_notation': 'p.(Glu2663Gly)'}
        view = browser.post('/ui-api/phase2-evidence/query', json=context).json()
        candidate, = view['candidates']
        assert candidate['review_defaults']['study_label'] == 'Huang et al. (2025)'
        result, = candidate['calibrations'][0]['matching_results']
        assert result['reported_criterion'] == 'PS3' and result['reported_strength'] == 'STRONG'
        assert candidate['measurement']['readouts'][0]['score'] == -.940087546241457
        response = browser.post('/ui-api/phase2-evidence/prepare', json={
            'baseline': view['baseline'], 'candidate_key': candidate['selection']['key']})
        assert response.status_code == 200, response.text
        payload = response.json()
        assert {item['locator']['sheet'] for item in payload['field_sources']
                if item['field'] == 'variant_result_summary'} == {'Table S3', 'Table S8'}
        assert all(item['input_ref'] in payload['input_refs'] for item in payload['field_sources'])
        assert all(not item['enabled'] and not item['evidence']['curated_strength'] for item in payload['manual_criteria'])
        item = deepcopy(next(item for item in payload['manual_criteria'] if item['code'] == 'PS3'))
        item['enabled'] = True
        item['evidence'].update(
            phase2_source={'snapshot': payload, 'snapshot_json': response.text,
                           'calibration_id': candidate['calibrations'][0]['source_id']},
            assay_scope='combined_mrna_protein', functional_conclusion='abnormal',
            curated_strength='Strong', calibration_status='reviewed_under_enigma_vcep',
            pathogenic_and_benign_controls_confirmed=True, calibration_summary='Reviewed VarCall calibration',
            functional_reviewed_by='Test reviewer',
        )
        request = ManualEvidenceRequest(variant_context=context, assessor='Test reviewer', assessed_at='2026-12-12',
            base_criteria=[{'name': code, 'strength': 'Supporting', 'points': 1, 'applies': True}
                           for code in ['PM2_Supporting', 'PP3']], manual_criteria=[item])
        working = ManualEvidenceService().evaluate(request)
        assert (working.total_points, working.predicted_class) == (6, 4)
        assert payload['source_measurement']['raw_records'][0]['source_total_points'] == '7'

        from litevidence.ingestion.pipeline import prepare_mavedb_import
        from litevidence.ingestion.policy import load_policy
        from litevidence.sources.kohler2026 import prepare_import
        from scripts.phase2_catalogue import check_release

        directory = DIRECTORY.parent
        hu_metadata = (directory / 'hu2024/metadata.json').read_bytes()
        hu_scores = (directory / 'hu2024/scores.csv').read_bytes()
        hu = prepare_mavedb_import(hu_metadata, hu_scores, load_policy(),
            service.reference_transcript('BRCA2'), service.normalizer('BRCA2'))
        store.save_import(hu, hu_metadata, hu_scores)
        other_metadata = (directory / 'kohler2026/metadata.json').read_bytes()
        other_scores = (directory / 'kohler2026/table_s2.csv').read_bytes()
        other = prepare_import(other_metadata, other_scores, service.reference_transcript('BRCA2'),
                               service.publication_normalizer('BRCA2'))
        resources = {item['sha256']: (directory / 'kohler2026' / item['path']).read_bytes()
                     for item in other['source_resources']}
        store.save_import(other, other_metadata, other_scores, resources=resources)
        catalogue = service.catalogue()
        overlap = catalogue.find_candidates(service.variant_query('BRCA2', 'c.7523G>T'))
        assert len(overlap['candidates']) >= 2
        check_release(catalogue)
    finally:
        with psycopg.connect(conninfo, autocommit=True) as connection:
            connection.execute(sql.SQL('DROP DATABASE {} WITH (FORCE)').format(sql.Identifier(name)))
