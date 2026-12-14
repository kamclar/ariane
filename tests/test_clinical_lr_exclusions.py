from datetime import date

import pytest

from backend.reference_data import pp4_bp5
from scripts.build_pp4_clinical_lr_snapshot import (
    BED_COLUMNS, _record_from_row, load_source_manifest,
)
from scripts.prepare_source_update import _clinical_lr_release


@pytest.fixture
def source_context():
    from scripts.build_pp4_clinical_lr_snapshot import DEFAULT_SOURCE_MANIFEST

    return load_source_manifest(DEFAULT_SOURCE_MANIFEST)


def source_row(*, cc='0.1', label='No evidence*', family='', combined='', source_code='Not informative'):
    return {**dict.fromkeys(BED_COLUMNS,''), 'name':'NM_000059.4:c.1146A>T',
        'chrom':'chr13','chromStart':'32333110','chromEnd':'32333111',
        'caseControlLR':cc,'zantiSuggestedCode':label,
        'familyHistoryCombinedLR':family,'combinedLR':combined,'ACMGcode':source_code}


def evaluate(row,context,monkeypatch):
    record=_record_from_row(row,'c.1146A>T','c.1146A>T',context)
    monkeypatch.setattr(pp4_bp5,'load_pp4_bp5_snapshot',lambda:({'BRCA2:c.1146A>T':record},{}))
    return pp4_bp5.evaluate_pp4_bp5('BRCA2','c.1146A>T'),record


def test_excluded_cc_lr_alone_has_no_combined_lr_or_criterion(source_context,monkeypatch):
    result,record=evaluate(source_row(),source_context,monkeypatch)
    assert result['applies'] is False
    assert result['points']==0 and result['code'] is None
    assert result['likelihood_ratio'] is None and result['candidate_likelihood_ratio'] is None
    assert result['likelihood_ratio_status']=='no_informative_evidence'
    assert result['application_status']=='not_informative'
    assert result['clinical_evidence_types']==[]
    assert result['likelihood_ratio_contribution_count']==0
    item,=record['source_components'][0]['clinical_data']
    assert item['lr']==.1 and item['included_in_combined_lr'] is False
    assert 'ENIGMA VCEP' in item['exclusion_reason']
    assert record['source_components'][0]['zanti_suggested_code']=='No evidence*'


@pytest.mark.parametrize('family,code,strength,points',[('20','PP4','Strong',4),('.02','BP5','Strong',-4)])
def test_excluded_cc_lr_does_not_weaken_or_strengthen_other_evidence(source_context,monkeypatch,family,code,strength,points):
    result,record=evaluate(source_row(family=family,combined=family,
        source_code=f'{code} - '+('Pathogenic' if code=='PP4' else 'Benign')+' - Strong'),source_context,monkeypatch)
    assert result['applies'] is True
    assert (result['code'],result['strength'],result['points'])==(code,strength,points)
    assert result['likelihood_ratio']==float(family)
    assert result['clinical_evidence_types']==['family_history']
    assert result['likelihood_ratio_contribution_count']==1
    assert result['single_strong_likely_benign_eligible'] is False
    assert len(record['source_components'][0]['clinical_data'])==2


def test_informative_case_control_lr_keeps_its_contribution(source_context,monkeypatch):
    result,_=evaluate(source_row(cc='.01',label='Benign Strong',combined='.01',
        source_code='BP5 - Benign - Strong'),source_context,monkeypatch)
    assert result['applies'] and result['code']=='BP5' and result['points']==-4
    assert result['clinical_evidence_types']==['case_control']
    assert result['likelihood_ratio_contribution_count']==1


@pytest.mark.parametrize('row',[
    source_row(combined='.1'),
    source_row(family='20',combined='2'),
    source_row(label='Benign Strong'),
    source_row(family='20'),
])
def test_inconsistent_publisher_combination_is_rejected(source_context,row):
    with pytest.raises(RuntimeError,match='combined LR'):
        _record_from_row(row,'c.1146A>T','c.1146A>T',source_context)


def test_excluded_zero_is_not_benign_evidence(source_context,monkeypatch):
    result,_=evaluate(source_row(cc='0'),source_context,monkeypatch)
    assert result['likelihood_ratio'] is None and result['points']==0
    assert not result['applies']


def test_all_pinned_excluded_case_control_values_are_marked_and_do_not_assign_cc_only_codes():
    snapshot,_=pp4_bp5.load_pp4_bp5_snapshot()
    excluded=[]
    for record in snapshot.values():
        for component in record['source_components']:
            if component['zanti_suggested_code']!='No evidence*':
                continue
            case,=[item for item in component['clinical_data'] if item['data_type']=='case_control']
            assert case['included_in_combined_lr'] is False and case['exclusion_reason']
            excluded.append(case)
            if not any(item['included_in_combined_lr'] for item in component['clinical_data']):
                assert record['combined_lr'] is None and record['points']==0 and record['criterion'] is None
    assert excluded


def test_descriptive_data_version_requires_a_verified_release_date():
    check={'remote_data_version':'Combined LRs from five publications'}
    assert _clinical_lr_release(check,date(2026,11,5))=='2026-11-05'
    with pytest.raises(RuntimeError,match='--release-date'):
        _clinical_lr_release(check,None)
    assert _clinical_lr_release({'remote_data_version':'2026-11-05'},None)=='2026-11-05'
