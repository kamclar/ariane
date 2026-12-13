from copy import deepcopy

import pytest

from backend.review.service import evaluate_manual_evidence
from backend.review.validation import manual_criterion_statuses
from tests.test_frontend_javascript import PHASE2_RECOMMENDATION, run_javascript


def criterion(code, points, strength='Strong', applies=True):
    return {'name': code, 'applies': applies, 'strength': strength, 'points': points}


def functional(code, *, reassessed=False):
    return {'code': code, 'enabled': True, 'notes': 'Reviewed assay result', 'references': ['Functional study'],
        'evidence': {'assay_scope': 'combined_mrna_protein',
            'functional_conclusion': 'normal' if code == 'BS3' else 'abnormal',
            'calibration_status': 'reviewed_under_enigma_vcep', 'curated_strength': 'Strong',
            'pathogenic_and_benign_controls_confirmed': True,
            'assay_name': 'Calibrated assay', 'source_citation': 'Functional study',
            'calibration_summary': 'Calibrated against pathogenic and benign controls',
            'variant_result_summary': 'Variant-specific result', 'functional_reviewed_by': 'Reviewer',
            'replaces_functional_criterion': reassessed,
            'table9_review_summary': 'The earlier assay is inapplicable because of the documented experimental design.' if reassessed else '',
        }}


@pytest.mark.parametrize('clinical_code', ['PP4', 'BP5'])
@pytest.mark.parametrize('confirmation,rationale', [(False, ''), (True, ''), (False, 'Source families reviewed')])
def test_bs4_cannot_reuse_a_clinical_lr_without_documented_independence(clinical_code, confirmation, rationale):
    base = [criterion(clinical_code, 4 if clinical_code == 'PP4' else -4)]
    item = {'code': 'BS4', 'enabled': True, 'notes': 'Segregation review', 'references': ['Family study'],
            'evidence': {'likelihood_ratio': .00011, 'independent_from_pp4_bp5': confirmation,
                         'independence_rationale': rationale}}
    status, = manual_criterion_statuses(base, [item])
    assert status['status'] == 'incomplete'
    assert 'independence' in status['message']
    with pytest.raises(ValueError, match='BS4.*independent'):
        evaluate_manual_evidence(base, [item])


def test_the_duplicated_lr_cannot_turn_the_working_vus_into_benign():
    base = [criterion('PS3', 4), criterion('PP3', 1, 'Supporting'), criterion('BP5', -4)]
    item = {'code': 'BS4', 'enabled': True, 'notes': 'LR already used in BP5', 'references': ['Same family'],
            'evidence': {'likelihood_ratio': .00011, 'independent_from_pp4_bp5': False}}
    with pytest.raises(ValueError, match='BS4.*independent'):
        evaluate_manual_evidence(base, [item])


def test_independent_bs4_is_usable_with_a_clinical_lr():
    item = {'code': 'BS4', 'enabled': True, 'notes': 'New family analysis', 'references': ['Independent family'],
            'evidence': {'likelihood_ratio': .48, 'independent_from_pp4_bp5': True,
                         'independence_rationale': 'The new family is absent from the combined LR source.'}}
    base = [criterion('PP4', 4)]
    assert manual_criterion_statuses(base, [item])[0]['status'] == 'ready'
    result = evaluate_manual_evidence(base, [item])
    assert {row['name'] for row in result['effective_criteria']} == {'PP4', 'BS4'}
    assert result['total_points'] == 3


def test_a_disabled_clinical_code_does_not_require_an_overlap_review():
    base = [criterion('BP5', -4, applies=False)]
    item = {'code': 'BS4', 'enabled': True, 'notes': 'Family analysis', 'references': ['Family study'],
            'evidence': {'likelihood_ratio': .48}}
    assert manual_criterion_statuses(base, [item])[0]['status'] == 'ready'
    assert evaluate_manual_evidence(base, [item])['total_points'] == -1


@pytest.mark.parametrize('code,opposite', [('BS3', 'PS3'), ('PS3', 'BS3')])
@pytest.mark.parametrize('explanation,withdrawal', [('', False), ('Assays compared', False), ('', True)])
def test_an_opposing_functional_code_needs_an_explanation_and_explicit_withdrawal(code, opposite, explanation, withdrawal):
    base = [criterion(opposite, 4 if opposite == 'PS3' else -4)]
    item = functional(code)
    item['evidence'].update(table9_review_summary=explanation, replaces_functional_criterion=withdrawal)
    status, = manual_criterion_statuses(base, [item])
    assert status['status'] == 'incomplete'
    with pytest.raises(ValueError, match='structured'):
        evaluate_manual_evidence(base, [item])


@pytest.mark.parametrize('code,opposite', [('BS3', 'PS3'), ('PS3', 'BS3')])
def test_a_documented_functional_reassessment_replaces_the_old_code_in_the_working_result(code, opposite):
    base = [criterion(opposite, 4 if opposite == 'PS3' else -4), criterion('PM2_Supporting', 1, 'Supporting')]
    original = deepcopy(base)
    item = functional(code, reassessed=True)
    assert manual_criterion_statuses(base, [item])[0]['status'] == 'ready'
    result = evaluate_manual_evidence(base, [item])
    assert base == original
    assert {row['name'] for row in result['effective_criteria']} == {code, 'PM2_Supporting'}
    assert result['total_points'] == (5 if code == 'PS3' else -3)
    assert next(row for row in result['effective_criteria'] if row['name'] == code)['evidence_origin'] == 'user_review'
    warning, = [row for row in result['evidence_interactions'] if row['mechanism'] == 'functional_reassessment']
    assert warning['suppressed'] == [opposite] and warning['retained'] == [code]


def test_ps3_and_bs3_cannot_both_be_selected_in_one_manual_review():
    items = [functional('PS3'), functional('BS3')]
    assert all(row['status'] == 'incomplete' for row in manual_criterion_statuses([], items))
    with pytest.raises(ValueError, match='one reviewed functional conclusion'):
        evaluate_manual_evidence([], items)


def test_withdrawn_bs3_cannot_support_bp7_rna_eligibility():
    base = [criterion('BS3', -4)]
    items = [functional('PS3', reassessed=True), {'code': 'BP7_RNA', 'enabled': True,
        'notes': 'RNA assessment', 'references': ['RNA study'], 'evidence': {
            'assay_scope': 'mrna_only', 'rna_conclusion': 'no_damaging_effect',
            'transcript_accession': 'NM_007294.4', 'tissue_or_cell_type': 'blood', 'nmd_assessed': 'not_applicable',
        }}]
    context = {'gene': 'BRCA1', 'c_notation': 'c.5123C>T', 'p_notation': 'p.(Ala1708Val)'}
    statuses = {row['code']: row for row in manual_criterion_statuses(base, items, context)}
    assert statuses['PS3']['status'] == 'ready'
    assert statuses['BP7_RNA']['status'] == 'incomplete'
    assert 'BS3' in statuses['BP7_RNA']['message']
    with pytest.raises(ValueError, match='BS3 is not met'):
        evaluate_manual_evidence(base, items, context)


def test_table9_already_assigning_the_opposite_code_requires_reassessment():
    context = {'gene': 'BRCA2', 'c_notation': 'c.7964A>G', 'p_notation': 'p.(Gln2655Arg)'}
    item = functional('BS3')
    status, = manual_criterion_statuses([], [item], context)
    assert status['status'] == 'incomplete'
    item['evidence']['table9_review_summary'] = 'Reviewed and resolved the prior assay disagreement.'
    assert manual_criterion_statuses([], [item], context)[0]['status'] == 'ready'


def test_browser_requires_explicit_replacement_of_the_automatic_opposite_code():
    result = run_javascript(PHASE2_RECOMMENDATION + """
model.result.criteria = [{name: 'PS3', applies: true}];
model.result.table9_audit = {reviewed: true, applies: true, code: 'PS3', reason: 'Abnormal calibrated result'};
model.manualAssessor = 'Reviewer';
candidate.calibrationChoice = calibration.source_id;
candidate.assayScope = 'combined_mrna_protein';
candidate.assayConfirmed = true;
candidate.calibrationConfirmed = true;
const before = model.phase2ReviewReady(candidate);
candidate.table9ReviewSummary = 'Earlier assay is inapplicable after design review.';
const explanationOnly = model.phase2ReviewReady(candidate);
candidate.replacesFunctionalCriterion = true;
const ready = model.phase2ReviewReady(candidate);
model.invalidatePhase2Review(candidate, true);
process.stdout.write(JSON.stringify({before, explanationOnly, ready,
    reset: candidate.replacesFunctionalCriterion,
    source: model.manualFunctionalSourceContext('BS3')}));
""")
    assert result == {'before': False, 'explanationOnly': False, 'ready': True, 'reset': False,
        'source': {'table9_lookup_status': 'opposing_code', 'table9_opposing_criterion': 'PS3',
                   'table9_source_summary': 'Abnormal calibrated result'}}


@pytest.mark.parametrize('reverse', [False, True])
def test_manual_clinical_lr_and_bs4_require_independence_in_either_input_order(reverse):
    clinical = {'code': 'PP4', 'enabled': True, 'notes': 'Combined LR review',
        'references': ['Clinical study'], 'evidence': {'clinical_lr_value': 3,
            'clinical_lr_scale': 'lr', 'source_review_status': 'reviewed',
            'source_citation': 'Clinical study', 'clinical_data_summary': 'Includes family data',
            'independence_review_confirmed': True}}
    bs4 = {'code': 'BS4', 'enabled': True, 'notes': 'Same family data', 'references': ['Same study'],
           'evidence': {'likelihood_ratio': .48}}
    items = [bs4, clinical] if reverse else [clinical, bs4]
    status = next(item for item in manual_criterion_statuses([], items) if item['code'] == 'BS4')
    assert status['status'] == 'incomplete'
    assert 'independence' in status['message']
    with pytest.raises(ValueError, match='BS4.*independent'):
        evaluate_manual_evidence([], items)
