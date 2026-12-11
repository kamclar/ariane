import re
from pathlib import Path

from backend.presentation.frontend import (
    NESTED_PARTIAL_NAMES,
    PARTIAL_NAMES,
    load_frontend_template,
)


FRONTEND_HTML = Path(__file__).resolve().parents[1] / "frontend" / "index.html"
FRONTEND_JS_DIR = Path(__file__).resolve().parents[1] / "frontend" / "static" / "js"
CLASSIFICATION_RESULT_CONTRACTS = (
    Path(__file__).resolve().parents[1] / "backend" / "contracts" / "result.py"
)


def frontend_html() -> str:
    return load_frontend_template(FRONTEND_HTML.parent)


def frontend_css() -> str:
    return "\n".join(
        path.read_text(encoding="utf-8")
        for path in sorted((FRONTEND_HTML.parent / "static" / "css").glob("*.css"))
    )


def frontend_javascript() -> str:
    return "\n".join(
        path.read_text(encoding="utf-8")
        for path in sorted(FRONTEND_JS_DIR.glob("*.js"))
    )


def test_frontend_source_is_split_into_bounded_feature_templates_and_stylesheets():
    shell = FRONTEND_HTML.read_text(encoding="utf-8")
    html = frontend_html()
    template_dir = FRONTEND_HTML.parent / "templates"
    css_dir = FRONTEND_HTML.parent / "static" / "css"

    assert len(shell.splitlines()) < 150
    assert "<!-- ARIANE_INCLUDE:" not in html
    for name in PARTIAL_NAMES:
        assert shell.count(f"<!-- ARIANE_INCLUDE:{name} -->") == 1
        partial = template_dir / f"{name}.html"
        assert partial.is_file()
        assert len(partial.read_text(encoding="utf-8").splitlines()) < 1000
    for name in NESTED_PARTIAL_NAMES:
        partial = template_dir / f"{name}.html"
        assert partial.is_file()
        assert len(partial.read_text(encoding="utf-8").splitlines()) < 300

    stylesheets = sorted(css_dir.glob("*.css"))
    referenced_stylesheets = set(
        re.findall(r'href="/static/css/([^"?]+\.css)(?:\?[^"?]*)?"', shell)
    )
    assert referenced_stylesheets
    assert {path.name for path in stylesheets} == referenced_stylesheets
    assert all(len(path.read_text(encoding="utf-8").splitlines()) < 600 for path in stylesheets)
    assert "style.css" not in shell

    scripts = sorted(FRONTEND_JS_DIR.glob("*.js"))
    assert scripts
    assert all(len(path.read_text(encoding="utf-8").splitlines()) < 400 for path in scripts)


def test_application_version_is_loaded_from_backend_and_visible_in_header_and_footer():
    html = frontend_html()
    javascript = frontend_javascript()

    assert 'id="ariane-version"' in html
    assert 'id="ariane-footer-version"' in html
    assert "this.setAppVersion(resources.version)" in javascript
    assert 'getElementById("ariane-version")' in javascript
    assert 'getElementById("ariane-footer-version")' in javascript
    assert "ARIANE v1.8.0" not in html


def test_applied_criteria_immediately_follows_classification_header():
    html = frontend_html()
    classification = html.index("<!-- Classification badge -->")
    criteria = html.index("<!-- Criteria table -->")
    narrative = html.index("<!-- Narrative summary -->")

    assert classification < criteria < narrative
    assert html.count("<!-- Criteria table -->") == 1


def test_variant_specific_not_applicable_criteria_are_compact_and_backend_driven():
    html = frontend_html()
    javascript = frontend_javascript()

    assert 'class="not-applicable-criteria-details"' in html
    assert "Not applicable to this variant" in html
    assert "Show codes and reasons" in html
    assert "result?.not_applicable_criteria" in html
    assert "item.reason" in html
    assert "Criteria that were not met" in html
    assert "result.not_applicable_criteria = this.sortCriterionList" in javascript
    assert "currentNotUsedCriteria()" not in html
    assert "De novo evidence is not calibrated" not in html


def test_point_thermometer_is_present_for_every_classified_result():
    html = frontend_html()
    thermometer = html.index('class="point-thermometer"')
    badge = html.index('class="class-badge"', thermometer)
    thermometer_markup = html[thermometer:badge]

    assert 'point-thermometer-mixed' in thermometer_markup
    assert 'point-thermometer-combination' in thermometer_markup
    assert 'x-show="result?.mixed_evidence"' not in thermometer_markup
    assert 'x-if="result?.mixed_evidence"' not in thermometer_markup
    assert ':style="{ top: pointMeterPosition(result?.total_points) + \'%\' }"' in thermometer_markup
    assert ">+10<" in thermometer_markup
    assert ">+6<" in thermometer_markup
    assert "&minus;2" in thermometer_markup
    assert "&minus;7" in thermometer_markup


def test_point_threshold_labels_use_the_corresponding_class_colours():
    css = frontend_css()

    expected_colours = {
        "pathogenic": "var(--class-5)",
        "likely-pathogenic": "var(--class-4)",
        "likely-benign": "var(--class-2)",
        "benign": "var(--class-1)",
    }
    for threshold, colour in expected_colours.items():
        assert f".threshold-{threshold} b {{ color: {colour}; }}" in css


def test_applied_criteria_show_class_and_evidence_direction_without_colour_only_cues():
    html = frontend_html()
    css = frontend_css()

    assert 'class="criteria-section criteria-section-classified"' in html
    assert ':class="`criteria-class-${result?.predicted_class}`"' in html
    for predicted_class in range(1, 6):
        assert f".criteria-section-classified.criteria-class-{predicted_class}" in css

    assert "criterion-badge-pathogenic" in html
    assert "criterion-badge-benign" in html
    assert "Number(c.points) > 0" in html
    assert "Number(c.points) < 0" in html
    assert "pathogenic evidence" in html
    assert "benign evidence" in html
    assert ".criterion-badge-pathogenic" in css
    assert ".criterion-badge-benign" in css


def test_evidence_details_are_collapsed_as_one_accessible_panel_by_default():
    html = frontend_html()
    css = frontend_css()
    start = html.index('<details class="evidence-details"')
    opening_tag = html[start:html.index(">", start) + 1]

    assert " open" not in opening_tag
    assert 'class="evidence-details-heading"' in html
    assert 'class="evidence-details-toggle" aria-hidden="true"' in html
    assert 'class="evidence-details-content"' in html
    assert '.evidence-details-toggle::before' in css
    assert '.evidence-details[open] .evidence-details-toggle::before' in css


def test_result_panels_share_a_small_typography_scale():
    css = frontend_css()

    for token in (
        "--result-panel-title-size",
        "--result-body-size",
        "--result-meta-size",
        "--result-small-size",
    ):
        assert token in css
    assert "font-size: var(--result-panel-title-size" in css
    assert "font-size: var(--result-body-size" in css
    assert "font-size: var(--result-meta-size" in css


def test_variant_specific_clinical_annotation_is_visible_but_not_scored():
    html = frontend_html()
    assert "result?.clinical_annotations" in html
    assert 'class="clinical-annotation-strip"' in html
    assert "annotation.affects_classification" not in html
    assert "annotation.source_url" in html
    assert "annotation.publications" in html


def test_rna_and_table9_evidence_labels_are_not_conflated():
    html = frontend_html()

    assert "result?.has_table9_functional_evidence" in html
    assert "result?.has_curated_rna_evidence" in html
    assert 'x-show="result?.has_functional_evidence"' not in html
    assert "ENIGMA Supplementary Tables 2 and 3" in html


def test_expert_panel_classification_difference_is_outside_collapsed_comparison():
    html = frontend_html()
    banner = html.index('class="expert-classification-difference')
    external = html.index('class="external-section"')

    assert banner < external
    assert "result?.external?.erepo_reconciliation_status === 'current_discordance'" in html
    assert "result?.external?.erepo_reconciliation_explanation" in html[banner:external]
    assert "Open the exact ERepo assertion" in html[banner:external]


def test_historical_erepo_context_is_not_labelled_as_current_discordance():
    html = frontend_html()

    assert "'historical_context', 'unversioned_context'" in html
    assert 'class="erepo-reconciliation-context"' in html
    assert "result?.external?.erepo_registry_published_date" in html
    assert "(result?.external?.erepo_registry_criteria_met || []).join(', ')" in html


def test_external_comparison_remains_visible_for_not_found_or_failed_sources():
    html = frontend_html()

    assert 'class="external-section"' in html
    assert "result?.external?.clinvar_message" in html
    assert "result?.external?.clinvar_error" in html
    assert "result?.external?.clingen_message" in html
    assert "result?.external?.clingen_error" in html
    assert "result?.external?.erepo_evidence_codes" in html


def test_clinical_lr_source_audit_is_visible_and_backend_driven():
    html = frontend_html()

    assert "result?.clinical_lr_audit" in html
    assert "PP4/BP5 clinical likelihood ratios" in html
    assert "Source combination" in html
    assert "used as one evidence item" in html
    assert "Published combined LR" in html
    assert "LR data status" in html
    assert "result?.clinical_lr_audit?.likelihood_ratio_status" in html
    assert "ENIGMA data release" in html
    assert "result?.clinical_lr_audit?.source_components" in html
    assert "result?.clinical_lr_audit?.overlap_assessment_sources || []" in html
    assert "Source label and VCEP threshold result differ" in html
    assert "result?.clinical_lr_audit?.threshold_comparison?.status === 'different'" in html
    assert "Source track label" in html
    assert "VCEP threshold result" in html
    assert "VCEP rule used" in html


def test_clinical_lr_statuses_have_user_facing_labels():
    html = frontend_html()
    formatters = (FRONTEND_JS_DIR / "formatters.js").read_text(encoding="utf-8")
    models = CLASSIFICATION_RESULT_CONTRACTS.read_text(encoding="utf-8")
    status_literal = re.search(
        r"likelihood_ratio_status:\s*Literal\[(.*?)\]", models, re.DOTALL
    )
    assert status_literal
    backend_statuses = re.findall(r'"([a-z_]+)"', status_literal.group(1))

    assert "likelihoodRatioStatusLabel(result?.clinical_lr_audit?.likelihood_ratio_status)" in html
    assert "likelihood_ratio_status?.replaceAll" not in html
    assert backend_statuses
    for status in backend_statuses:
        assert f'{status}:' in formatters

    assert 'source_reported_zero: "The source reports a combined LR of zero."' in formatters
    assert "LR data status was not reported." in formatters


def test_population_audit_shows_founder_and_coverage_eligibility():
    html = frontend_html()

    assert "Founder exception review" in html
    assert "PM2 coverage method" in html
    assert "Coverage mean depth" in html
    assert "Classification compatible" in html
    assert "dataset.coverage.compatibility_reason" in html


def test_variant_input_can_synchronise_the_explicit_gene_selector():
    html = frontend_html()
    javascript = frontend_javascript()

    assert '@input="syncGeneFromVariantInput()"' in html
    assert '@change="syncGeneFromVariantInput()"' in html
    assert 'x-show="geneAutoSwitchNotice"' in html
    assert "explicitGeneFromVariantInput()" in javascript
    assert "syncGeneFromVariantInput()" in javascript
    assert "this.configuredGenes.find" in javascript
    assert "item.reference_transcript" in javascript


def test_future_genes_are_disabled_presentation_only_entries_with_clingen_context():
    html = frontend_html()
    future_group = re.search(
        r'<optgroup label="Future genes — classification not available">(.*?)</optgroup>',
        html,
        re.DOTALL,
    )

    assert future_group
    options = future_group.group(1)
    assert '<option value="ATM" disabled>ATM — under construction</option>' in options
    assert '<option value="PALB2" disabled>PALB2 — under construction</option>' in options
    assert '<option value="TP53" disabled>TP53 — planned</option>' in options
    assert 'aria-describedby="future-gene-hint"' in html
    assert 'id="future-gene-hint"' in html
    for url in (
        "https://clinicalgenome.org/affiliation/50039/",
        "https://clinicalgenome.org/affiliation/50013/",
    ):
        assert re.search(
            rf'href="{re.escape(url)}"\s+target="_blank" rel="noopener noreferrer"',
            html,
        )


def test_unreviewed_splice_ps1_pilot_is_not_exposed_in_production_ui():
    project_root = FRONTEND_HTML.parents[1]
    html = frontend_html()
    javascript = frontend_javascript()
    backend_main = (project_root / "backend" / "main.py").read_text(encoding="utf-8")

    assert not (project_root / "backend" / "data" / "splice_ps1_reference_set.json").exists()
    assert not (project_root / "backend" / "modules" / "splice_ps1_reference.py").exists()
    assert "splice_ps1_reference_candidates" not in backend_main
    assert "PS1_SPLICE_REFERENCE_PATH" not in backend_main
    assert "splice_ps1_reference_candidates" not in javascript
    assert "splicePs1ReferenceSet" not in javascript
    assert "applySplicePs1Candidate(item)" not in javascript
    assert "Candidate reference variant from pilot set" not in html
    assert "Candidate reference variant from ENIGMA ST2" in html
    assert "Why PS1 cannot be assigned from ST2 alone" in html
    assert "reference P/LP classification assigned using VCEP specifications" in html
    assert "precisely the same splice event" in html
    assert "similar to or stronger than the reference prediction" in html
    assert "positions of both variants within the donor or acceptor motif" in html
    assert "baseline PP3 or PVS1 result" in html
    assert "concurrent protein-level consequence" in html
    assert "applySplicePs1CandidateFacts(item)" in html
    ps1_javascript = (FRONTEND_JS_DIR / "manual-review-ps1.js").read_text(encoding="utf-8")
    safe_prefill_start = ps1_javascript.index("applySplicePs1CandidateFacts(item)")
    safe_prefill = ps1_javascript[safe_prefill_start:]
    assert "curated_strength" not in safe_prefill
    assert "same_splice_event_confirmed" not in safe_prefill
    assert "prediction_strength_comparison" not in safe_prefill
    assert "PS1_SPLICE" in html
    assert "ARIANE does not infer this strength automatically" in html


def test_decision_path_stays_inside_applied_criteria_details():
    html = frontend_html()
    criteria = html.index("<!-- Criteria table -->")
    narrative = html.index("<!-- Narrative summary -->")
    fragment = html[criteria:narrative]

    assert "Show decision path" in fragment
    assert "Open full decision tree" in fragment
    assert "c.decision_path" in fragment
    assert 'class="criterion-composite-row"' in fragment
    assert '<td colspan="4">' in fragment
    assert 'class="criterion-summary-grid"' in fragment


def test_complete_table9_audit_is_available_below_the_criterion():
    html = frontend_html()

    assert 'class="table9-audit-details"' in html
    assert "Show complete Table 9 evidence" in html
    assert "c.table9_audit?.standardised_text" in html
    assert "c.table9_audit?.assay_results" in html
    assert "Published RNA result" in html
    assert "Predicted or observed splicing" in html


def test_embedded_decision_path_uses_full_width_without_horizontal_scrollbar():
    css = frontend_css()
    javascript = frontend_javascript()

    graph_start = css.index(".decision-path-graph {")
    svg_start = css.index(".decision-path-svg {", graph_start)
    graph_rule = css[graph_start:svg_start]
    svg_rule = css[svg_start:css.index(".decision-path-svg .path-edge-active", svg_start)]

    assert "overflow: hidden" in graph_rule
    assert "overflow-x: auto" not in graph_rule
    assert "width: 100%" in svg_rule
    assert "min-height: 250px" in svg_rule
    assert "const columns = Math.min(3, nodes.length)" in javascript
    assert "const verticalGap = 88" in javascript


def test_rules_navigation_labels_are_not_left_to_global_button_colours():
    html = frontend_html()
    css = frontend_css()

    assert ">Decision trees</button>" in html
    assert ">Original figures</button>" in html
    assert ">Tables</button>" in html
    assert ">Sources and versions</button>" in html
    assert ".rules-subtabs button" in css
    assert "color: var(--color-text);" in css


def test_decision_tree_is_responsive_without_horizontal_scrollbar():
    css = frontend_css()
    javascript = frontend_javascript()

    canvas_rule = css[css.index(".decision-tree-canvas"):css.index(".decision-tree-svg")]
    svg_rule = css[css.index(".decision-tree-svg {"):css.index(".decision-tree-svg .tree-connector")]

    assert "overflow: hidden" in canvas_rule
    assert "overflow-x: auto" not in canvas_rule
    assert "width: 100%" in svg_rule
    assert "width: max(" not in svg_rule
    assert 'preserveAspectRatio="xMidYMin meet"' in javascript
    assert "roundedOrthogonalPath(points, radius = 10)" in javascript
    assert "treeEdgeLabelPosition(points, edge)" in javascript
    assert 'markerUnits="userSpaceOnUse"' in javascript


def test_manual_review_ui_has_no_strength_override_control():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "Reviewer-selected strength" not in html
    assert "reviewer override" not in html
    assert "override_strength" not in html
    assert "override_strength" not in javascript
    assert "reviewer_selected_strength" not in javascript
    assert "Criterion strength is calculated by the backend" in html


def test_frontend_does_not_calculate_manual_criterion_strength_or_eligibility():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "suggestedManualStrength" not in javascript
    assert "numberOrNull" not in javascript
    assert "rule_derived_strength" not in javascript
    assert "Math.log10(2.08)" not in javascript
    assert "the submitted evidence does not meet an ENIGMA" not in javascript
    assert "Assessor and assessment date are required" not in javascript
    assert "evidence notes and at least one reference are required" not in javascript
    assert "Criterion strength is calculated by the backend" in html
    assert "criterion.suggested_strength" in html
    assert "criterion.selected_strength" in html


def test_manual_review_navigation_uses_backend_groups_and_statuses():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "Form guide" in html
    assert "manualReviewRecommendation(item.code)?.status_label" in html
    assert "reviewVisibleGroups()" in html
    assert "this.manualReviewGroups()" in javascript
    assert "this.manualDefinition(left.code).criterion_order" in javascript
    assert 'namespace.api.request("/ui-api/manual-evidence/status"' in javascript
    assert "manualCriterionStatuses" in javascript
    assert "Ready: ${status.suggested_strength}" in javascript
    assert "case_control_country_matched" not in javascript[
        javascript.index("async refreshManualFormStatuses()"):
        javascript.index("async resolveProteinPs1Reference(item)")
    ]


def test_manual_review_persistence_is_authenticated_and_versioned():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "Save immutable review draft" in html
    assert "Approval creates a new immutable version" in html
    assert "Do not enter names, dates of birth" in html
    assert 'namespace.api.request("/api/review-records"' in javascript
    assert "/approve`" in javascript
    assert "attestation_confirmed" in javascript
    assert "persisted_review_record" in javascript


def test_recommended_manual_criterion_is_offered_without_automatic_assignment():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "Start review" in html
    assert "Review options" not in html
    assert "reviewWorkflowSteps()" in html
    assert "ARIANE found variant-specific evidence for" not in html
    assert "Form guide" in html
    assert "recommendation.available" in html
    assert "recommendation.next_step" in html
    assert "openReviewWorkflowForm(recommendation.code)" in html
    assert html.index("review-workflow-entry") < html.index("<!-- Criteria table -->")
    assert "manual-evidence-section-recommended" in html
    assert "Evidence review and working result" in html
    assert "Further evidence to consider" in html
    assert "reviewFollowUpRecommendations()" in html
    assert "reviewHistory" in html
    assert html.index("Criteria included in the working result") < html.index("Further evidence to consider")
    assert "Calculate working result" in html
    assert "workingReviewCriteria()" in html
    assert 'manualReviewOpen: false' in javascript
    assert "this.manualReviewOpen = true" in javascript
    assert "manual-criterion-${code}" in javascript

    manual_review = (FRONTEND_JS_DIR / "manual-review.js").read_text(encoding="utf-8")
    prefill_start = manual_review.index("prefillManualReviewFromResult() {")
    prefill = manual_review[prefill_start:]
    assert "item.enabled = true" not in prefill


def test_protein_ps1_reference_facts_are_requested_from_backend():
    html = frontend_html()
    javascript = frontend_javascript()

    assert "Complete reference facts" in html
    assert "Assessed variant" in html
    assert "Assessed protein consequence" in html
    assert "`${result.gene} ${result.c_notation}`" in html
    assert "resolveProteinPs1Reference(item)" in html
    assert 'namespace.api.request("/ui-api/manual-evidence/resolve-ps1-reference"' in javascript
    assert "resolved.reference.p_notation" in javascript
    assert "resolved.assessed.spliceai_score" in javascript
    assert "resolved.reference.spliceai_score" in javascript
    assert "resolved.classification_verification" in javascript
    assert "review.manual_review_prefill" in javascript
    assert "const requiredSources" not in javascript
    assert "Using the ClinVar aggregate conclusion itself" in html
    assert "would be circular" in html
    resolver_start = javascript.index("async resolveProteinPs1Reference(item)")
    resolver_end = javascript.index("applySplicePs1CandidateFacts(item)", resolver_start)
    assert "item.references =" not in javascript[resolver_start:resolver_end]


def test_manual_review_ui_collects_required_enigma_stipulations():
    html = frontend_html()
    javascript = frontend_javascript()

    for field in (
        "case_control_country_matched",
        "case_control_ethnicity_matched",
        "cooccurring_variant_classification_basis",
        "vua_benign_population_review",
        "very_strong_effect_basis",
    ):
        assert field in html
        assert field in javascript

    assert "Classified using VCEP specifications" in html
    assert "Does not meet a benign population evidence code" in html
    assert "Effect evidence relevant to PP1 Very Strong" in html
