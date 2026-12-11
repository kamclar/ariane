import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest


FRONTEND_JS_DIR = Path(__file__).resolve().parents[1] / "frontend" / "static" / "js"
APPLICATION_SCRIPTS = (
    "api.js",
    "composition.js",
    "core.js",
    "rules.js",
    "graphs.js",
    "classification.js",
    "formatters.js",
    "review-guidance.js",
    "review-workflow.js",
    "review-follow-up.js",
    "review-history.js",
    "manual-review.js",
    "manual-review-api.js",
    "manual-review-ps1.js",
    "manual-review-persistence.js",
    "phase2-evidence.js",
    "batch.js",
    "app.js",
)
SHELL_SCRIPTS = ("startup.js", *APPLICATION_SCRIPTS)

PHASE2_SCENARIO = """
const model = ariane();
model.result = { gene: "BRCA2", c_notation: "c.7448G>A", p_notation: "p.(Ser2483Asn)", criteria: [] };
model.resetManualItems();
model.refreshManualFormStatuses = () => Promise.resolve();
const calibration = { source_id: "calibration-1", title: "Reported calibration", primary: true,
    research_use_only: false, matching_ranges: [{ label: "Normal", functional_classification: "normal",
    reported_criterion: "BS3", reported_strength: "MODERATE" }] };
const candidate = { selection: { key: "candidate-1" }, calibrations: [calibration],
    dataset: { references: ["https://pubmed.ncbi.nlm.nih.gov/38417439/"] } };
const baseline = { query: { gene: "BRCA2", c_notation: "c.7448G>A" } };
"""

FANCONI_SCENARIO = """
const model = ariane();
model.result = { gene: "BRCA2", c_notation: "c.7964A>G", p_notation: "p.(Gln2655Arg)", criteria: [] };
model.resetManualItems();
model.refreshManualFormStatuses = () => Promise.resolve();
const source = { status: "ready", cases: [{ case_id: "ST9:32" }], manual_criterion: {
    code: "PM3", enabled: false, evidence: { evidence_points: null,
        cooccurring_variant_classification_basis: "not_assessed", vua_benign_population_review: "not_assessed",
        fanconi_source: { cases: [{ case_id: "ST9:32", other_allele: { c_notation: "c.2830A>T" } }] } },
    notes: "Reported Fanconi anemia case", references: ["https://pubmed.ncbi.nlm.nih.gov/20608899/"] } };
"""


def test_fanconi_context_is_offered_without_selecting_or_scoring_pm3():
    result = run_javascript(FANCONI_SCENARIO + """
(async () => {
    source.manual_criterion.evidence = new Proxy(source.manual_criterion.evidence, {});
    window.ArianeFrontend.api = { request: async () => ({ ok: true, json: async () => source }) };
    await model.loadFanconiEvidence();
    const form = model.manualItems.find(item => item.code === "PM3");
    const enabledBefore = form.enabled;
    model.openPhase2Evidence();
    const offered = form.evidence.fanconi_source.cases[0].other_allele.c_notation;
    source.manual_criterion.evidence.fanconi_source.cases[0].other_allele.c_notation = "changed";
    process.stdout.write(JSON.stringify({ enabledBefore, enabledAfter: form.enabled,
        points: form.evidence.evidence_points, basis: form.evidence.cooccurring_variant_classification_basis,
        population: form.evidence.vua_benign_population_review, recommendations: model.manualReviewRecommendations().map(x => x.code),
        original: form.evidence.fanconi_source.cases[0].other_allele.c_notation, offered,
        references: form.references, opened: model.phase2ManualEntryOpen }));
})();
""")
    assert result == {"enabledBefore": False, "enabledAfter": True, "points": None, "basis": "not_assessed",
        "population": "not_assessed", "recommendations": ["PM3"], "original": "c.2830A>T", "offered": "c.2830A>T",
        "references": "https://pubmed.ncbi.nlm.nih.gov/20608899/", "opened": True}


def test_opening_fanconi_context_preserves_existing_manual_assessments():
    result = run_javascript(FANCONI_SCENARIO + """
model.fanconiReview = source;
const form = model.manualItems.find(item => item.code === "PM3");
Object.assign(form.evidence, { evidence_points: 2, cooccurring_variant_classification_basis: "vcep_specifications" });
form.notes = "Existing review";
model.manualLoading = true;
model.enableManualCriterion("PM3");
model.enableManualCriterion("PM3");
process.stdout.write(JSON.stringify({ points: form.evidence.evidence_points,
    basis: form.evidence.cooccurring_variant_classification_basis, notes: form.notes, loading: model.manualLoading }));
""")
    assert result == {"points": 2, "basis": "vcep_specifications",
        "notes": "Existing review\n\nReported Fanconi anemia case", "loading": False}


def test_fanconi_response_for_a_previous_variant_is_discarded():
    result = run_javascript(FANCONI_SCENARIO + """
(async () => {
    let finish;
    window.ArianeFrontend.api = { request: () => new Promise(resolve => { finish = resolve; }) };
    const pending = model.loadFanconiEvidence();
    model.resetManualItems();
    finish({ ok: true, json: async () => source });
    await pending;
    process.stdout.write(JSON.stringify({ context: model.fanconiReview, error: model.fanconiError,
        enabled: model.manualItems.some(item => item.enabled) }));
})();
""")
    assert result == {"context": None, "error": "", "enabled": False}


def test_rna_prefill_preserves_source_data_without_confirming_the_criterion():
    result = run_javascript(FANCONI_SCENARIO + """
const rna = { source_citation: 'PMID:1', source_references: ['PMID:1', 'PMID:2'],
    table4_context: 'Reported exon skipping', transcripts: [{fraction: 0}] };
model.result.rna_review = {recommended: true, manual_review_prefill: rna, source_url: 'https://example.org/st2'};
model.loadPhase2Evidence = () => Promise.resolve();
model.loadFanconiEvidence = () => Promise.resolve();
const form = model.manualItems.find(item => item.code === 'PVS1_RNA');
form.notes = 'Existing review';
form.enabled = true;
model.prefillManualReviewFromResult();
model.prefillManualReviewFromResult();
rna.transcripts[0].fraction = 1;
process.stdout.write(JSON.stringify({enabled: form.enabled, notes: form.notes,
    references: form.references, fraction: form.evidence.transcripts[0].fraction}));
""")
    assert result == {"enabled": False, "notes": "Existing review\n\nReported exon skipping",
        "references": "PMID:1\nPMID:2\nhttps://example.org/st2", "fraction": 0}


def test_unavailable_fanconi_source_is_distinct_from_no_matching_cases():
    result = run_javascript(FANCONI_SCENARIO + """
(async () => {
    window.ArianeFrontend.api = { request: async () => ({ ok: false }) };
    await model.loadFanconiEvidence();
    const unavailable = model.fanconiError;
    window.ArianeFrontend.api = { request: async () => ({ ok: true, json: async () => ({status: "ready", cases: []}) }) };
    await model.loadFanconiEvidence();
    process.stdout.write(JSON.stringify({ unavailable, error: model.fanconiError, cases: model.fanconiReview.cases }));
})();
""")
    assert result == {"unavailable": "Fanconi anemia source records could not be loaded.", "error": "", "cases": []}


def test_browser_shell_loads_every_application_script_in_dependency_order():
    shell = (FRONTEND_JS_DIR.parents[1] / "index.html").read_text(encoding="utf-8")
    positions = [shell.index(f"/static/js/{filename}") for filename in SHELL_SCRIPTS]

    assert positions == sorted(positions)
    loaded_names = set(re.findall(r'/static/js/([^"?]+)\?v=', shell))
    assert loaded_names == set(SHELL_SCRIPTS)


def test_browser_shell_has_a_visible_fallback_for_incomplete_startup():
    shell = (FRONTEND_JS_DIR.parents[1] / "index.html").read_text(encoding="utf-8")
    startup = (FRONTEND_JS_DIR / "startup.js").read_text(encoding="utf-8")

    assert 'id="frontend-startup-error"' in shell
    assert "arianeReady" in startup
    assert "message.hidden = false" in startup


def run_javascript(body: str) -> dict:
    node = shutil.which("node")
    if not node:
        pytest.skip("Node.js is required to execute frontend behavior tests")
    prelude = f"""
const fs = require("fs");
const vm = require("vm");
global.window = {{
    ArianeFrontend: {{}},
    location: {{ href: "http://localhost/" }},
    requestAnimationFrame: callback => callback(),
}};
global.document = {{
    getElementById: () => null,
    createElement: () => ({{ click() {{}} }}),
}};
global.navigator = {{ userAgent: "frontend-test" }};
for (const filename of {json.dumps(APPLICATION_SCRIPTS)}) {{
    vm.runInThisContext(
        fs.readFileSync(`${{process.argv[1]}}/${{filename}}`, "utf8"),
        {{ filename }},
    );
}}
"""
    completed = subprocess.run(
        [node, "-e", prelude + body, str(FRONTEND_JS_DIR)],
        text=True,
        capture_output=True,
        check=True,
    )
    return json.loads(completed.stdout)


PHASE2_RECOMMENDATION = PHASE2_SCENARIO + """
model.manualDefinitions = { PS3: { allowed_strengths: ['Strong'] }, BS3: { allowed_strengths: ['Strong'] } };
candidate.mapping = { status: 'exact_dna' };
calibration.private = false;
calibration.sources = { methodSources: ['PMID:1'], thresholdSources: ['PMID:2'], evidenceSources: ['PMID:3'] };
calibration.matching_ranges[0].reported_strength = 'STRONG';
"""


def test_published_evidence_prepares_a_proposal_without_confirming_it():
    result = run_javascript(PHASE2_RECOMMENDATION + """
(async () => {
    window.ArianeFrontend.api = { request: async () => ({ ok: true, json: async () => ({
        schema_version: "2.0", status: "ready", candidates: [candidate], baseline,
    }) }) };
    await model.loadPhase2Evidence();
    process.stdout.write(JSON.stringify({ choice: model.phase2Candidates[0].calibrationChoice,
        suggested: model.phase2CalibrationRecommendation(model.phase2Candidates[0]).calibration_id,
        opened: model.manualReviewOpen, enabled: model.manualItems.some(item => item.enabled) }));
})();
""")
    assert result == {"choice": "calibration-1", "suggested": "calibration-1", "opened": True, "enabled": False}


def test_publication_assignment_uses_its_own_result_without_mavedb_attribution_or_source_points():
    result = run_javascript(PHASE2_RECOMMENDATION + """
calibration.input_kind = 'reported_assignment';
calibration.matching_results = calibration.matching_ranges;
delete calibration.matching_ranges;
const suggestion = model.phase2CalibrationRecommendation(candidate);
const summary = model.phase2RangeSummary(calibration);
calibration.matching_results = [];
process.stdout.write(JSON.stringify({ suggestion, summary,
    withoutResult: model.phase2CalibrationRecommendation(candidate),
    enabled: model.manualItems.some(item => item.enabled) }));
""")
    assert result["suggestion"]["code"] == "BS3"
    assert "Published functional assignment" in result["suggestion"]["reason"]
    assert "MaveDB" not in result["suggestion"]["reason"]
    assert "points" not in result["summary"]
    assert result["withoutResult"] is None
    assert result["enabled"] is False


@pytest.mark.parametrize(("code", "conclusion"), [("PS3", "abnormal"), ("BS3", "normal")])
def test_calibration_suggestion_reports_the_source_result_without_assigning_evidence(code, conclusion):
    result = run_javascript(PHASE2_RECOMMENDATION + f"""
calibration.matching_ranges[0].reported_criterion = {json.dumps(code)};
calibration.matching_ranges[0].functional_classification = {json.dumps(conclusion)};
candidate.calibrationChoice = 'user-choice';
process.stdout.write(JSON.stringify({{ suggestion: model.phase2CalibrationRecommendation(candidate),
    choice: candidate.calibrationChoice, enabled: model.manualItems.some(item => item.enabled),
    strengths: model.manualItems.filter(item => item.evidence.curated_strength) }}));
""")
    assert result["suggestion"]["calibration_id"] == "calibration-1"
    assert "primary by MaveDB" in result["suggestion"]["reason"]
    assert f"{code} Strong" in result["suggestion"]["reason"]
    assert result["choice"] == "user-choice"
    assert result["enabled"] is False
    assert result["strengths"] == []


@pytest.mark.parametrize("change", [
    "calibration.research_use_only = true;",
    "delete calibration.research_use_only;",
    "calibration.primary = false;",
    "calibration.private = true;",
    "calibration.superseded_by = 'new-version';",
    "calibration.has_published_replacement = true;",
    "candidate.mapping.status = 'ambiguous';",
    "calibration.matching_ranges = [];",
    "calibration.matching_ranges.push({...calibration.matching_ranges[0]});",
    "delete calibration.sources.evidenceSources;",
    "calibration.matching_ranges[0].reported_strength = 'MODERATE';",
    "calibration.matching_ranges[0].reported_criterion = 'PS4';",
    "calibration.matching_ranges[0].functional_classification = 'abnormal';",
    "candidate.calibrations.push({...calibration, source_id: 'another-primary'});",
    "model.manualDefinitions = {};",
])
def test_calibration_is_not_suggested_when_the_source_or_form_is_unsuitable(change):
    result = run_javascript(PHASE2_RECOMMENDATION + change + """
process.stdout.write(JSON.stringify({ suggestion: model.phase2CalibrationRecommendation(candidate) }));
""")
    assert result == {"suggestion": None}


def test_published_evidence_link_opens_and_scrolls_to_the_form_without_enabling_criteria():
    result = run_javascript(PHASE2_RECOMMENDATION + """
let destination;
document.getElementById = id => ({ scrollIntoView: () => { destination = id; } });
model.openPhase2Evidence();
process.stdout.write(JSON.stringify({ destination, opened: model.manualReviewOpen,
    enabled: model.manualItems.some(item => item.enabled) }));
""")
    assert result == {"destination": "phase2-evidence", "opened": True, "enabled": False}


def test_source_copy_preserves_snapshot_and_requires_a_new_manual_decision():
    result = run_javascript(PHASE2_SCENARIO + """
(async () => {
    const snapshot = { schema_version: "2.0", payload_sha256: "snapshot-1", calibration_selections: {},
        manual_criteria: [{ code: "BS3", evidence: { curated_strength: "", calibration_status: "not_reviewed",
            pathogenic_and_benign_controls_confirmed: false }, notes: "Reported score", references: ["PMID:38417439"] }] };
    window.ArianeFrontend.api = { request: async () => ({ ok: true, text: async () => JSON.stringify(snapshot) }) };
    model.phase2Baseline = baseline;
    candidate.calibrationChoice = calibration.source_id;
    const form = model.manualItems.find(item => item.code === "BS3");
    form.enabled = true;
    form.evidence.curated_strength = "Strong";
    form.evidence.pathogenic_and_benign_controls_confirmed = true;
    await model.prefillPhase2Evidence(candidate, "BS3");
    process.stdout.write(JSON.stringify({ enabled: form.enabled, strength: form.evidence.curated_strength,
        controls: form.evidence.pathogenic_and_benign_controls_confirmed,
        conclusion: form.evidence.functional_conclusion, source: form.evidence.phase2_source,
        summary: form.evidence.calibration_summary }));
})();
""")
    assert result["enabled"] is False
    assert result["strength"] == ""
    assert result["controls"] is False
    assert result["conclusion"] == "normal"
    assert result["source"]["calibration_id"] == "calibration-1"
    assert result["source"]["snapshot"]["calibration_selections"] == {}
    assert "BS3 Moderate" in result["summary"]


def test_source_request_for_previous_variant_cannot_overwrite_current_state():
    result = run_javascript(PHASE2_SCENARIO + """
(async () => {
    let finish;
    window.ArianeFrontend.api = { request: () => new Promise(resolve => { finish = resolve; }) };
    const pending = model.loadPhase2Evidence();
    model.result = { gene: "BRCA1", c_notation: "c.1A>G" };
    model.resetManualItems();
    finish({ ok: true, json: async () => ({ schema_version: "2.0", status: "ready", candidates: [candidate], baseline }) });
    await pending;
    process.stdout.write(JSON.stringify({ status: model.phase2EvidenceStatus, candidates: model.phase2Candidates }));
})();
""")
    assert result == {"status": "idle", "candidates": []}


def test_source_copy_requires_an_explicit_calibration_choice():
    result = run_javascript(PHASE2_SCENARIO + """
(async () => {
    let calls = 0;
    window.ArianeFrontend.api = { request: () => { calls += 1; } };
    candidate.calibrationChoice = "";
    await model.prefillPhase2Evidence(candidate, "BS3");
    process.stdout.write(JSON.stringify({ calls, sources: model.manualItems.filter(item => item.evidence.phase2_source).length }));
})();
""")
    assert result == {"calls": 0, "sources": 0}


PHASE2_CONFIRMATION = PHASE2_RECOMMENDATION + """
model.manualAssessor = 'Reviewer';
model.phase2Baseline = baseline;
candidate.calibrationChoice = calibration.source_id;
candidate.assayScope = 'protein_only';
candidate.assayConfirmed = true;
candidate.calibrationConfirmed = true;
const calls = [];
const snapshot = { schema_version: '2.0', payload_sha256: 'snapshot-1', calibration_selections: {},
    candidate_selections: [candidate.selection], manual_criteria: [{ code: 'BS3',
        evidence: { curated_strength: '', calibration_status: 'not_reviewed',
            pathogenic_and_benign_controls_confirmed: false }, notes: 'Reported score', references: ['PMID:1'] }] };
model.refreshManualFormStatuses = async () => {
    model.manualCriterionStatuses = {BS3: {status: 'ready'}};
};
window.ArianeFrontend.api = { request: async (path, request) => {
    calls.push({path, payload: JSON.parse(request.body)});
    return {ok: true, text: async () => JSON.stringify(snapshot), json: async () => ({evaluated: true})};
} };
"""


def test_copying_new_source_data_discards_an_inflight_evaluation():
    result = run_javascript(PHASE2_CONFIRMATION + """
(async () => {
    let finish;
    window.ArianeFrontend.api = {request: (path) => path.endsWith('/evaluate')
        ? new Promise(resolve => {finish = resolve;})
        : Promise.resolve({ok: true, text: async () => JSON.stringify(snapshot)})};
    const pending = model.evaluateManualEvidence();
    await model.prefillPhase2Evidence(candidate, 'BS3');
    finish({ok: true, json: async () => ({stale: true})});
    await pending;
    const form = model.manualItems.find(item => item.code === 'BS3');
    process.stdout.write(JSON.stringify({result: model.manualResult, loading: model.manualLoading,
        enabled: form.enabled, source: form.evidence.phase2_source.snapshot.payload_sha256}));
})();
""")
    assert result == {"result": None, "loading": False, "enabled": False, "source": "snapshot-1"}


@pytest.mark.parametrize("missing", [
    "candidate.assayConfirmed = false;",
    "candidate.calibrationConfirmed = false;",
    "candidate.assayScope = '';",
    "model.manualAssessor = ' ';",
    "calibration.research_use_only = true;",
    "model.result.criteria = [{name: 'BS3', applies: true}];",
])
def test_compact_review_requires_both_confirmations_identity_and_applicable_source(missing):
    result = run_javascript(PHASE2_CONFIRMATION + missing + """
(async () => {
    await model.applyPhase2Evidence(candidate);
    process.stdout.write(JSON.stringify({calls, enabled: model.manualItems.some(item => item.enabled)}));
})();
""")
    assert result == {"calls": [], "enabled": False}


def test_confirmed_compact_review_uses_existing_evaluation_and_preserves_the_original_source():
    result = run_javascript(PHASE2_CONFIRMATION + """
(async () => {
    await model.applyPhase2Evidence(candidate);
    process.stdout.write(JSON.stringify({calls, result: model.manualResult, applying: model.phase2Applying}));
})();
""")
    assert [call["path"] for call in result["calls"]] == [
        "/ui-api/phase2-evidence/prepare", "/ui-api/manual-evidence/evaluate",
    ]
    payload = result["calls"][1]["payload"]
    item = next(item for item in payload["manual_criteria"] if item["code"] == "BS3")
    assert payload["assessor"] == "Reviewer"
    assert item["enabled"] is True
    assert item["evidence"]["curated_strength"] == "Strong"
    assert item["evidence"]["functional_reviewed_by"] == "Reviewer"
    assert item["evidence"]["functional_conclusion"] == "normal"
    assert item["evidence"]["assay_scope"] == "protein_only"
    assert item["evidence"]["calibration_status"] == "reviewed_under_enigma_vcep"
    assert item["evidence"]["pathogenic_and_benign_controls_confirmed"] is True
    snapshot = item["evidence"]["phase2_source"]["snapshot"]
    assert snapshot["calibration_selections"] == {}
    assert snapshot["manual_criteria"][0]["evidence"]["curated_strength"] == ""
    assert snapshot["manual_criteria"][0]["evidence"]["pathogenic_and_benign_controls_confirmed"] is False
    assert result["result"] == {"evaluated": True}
    assert result["applying"] is False


def test_compact_review_does_not_evaluate_evidence_rejected_by_existing_status_checks():
    result = run_javascript(PHASE2_CONFIRMATION + """
(async () => {
    model.refreshManualFormStatuses = async () => {
        model.manualCriterionStatuses = {BS3: {status: 'incomplete', message: 'Calibration needs information'}};
    };
    await model.applyPhase2Evidence(candidate);
    process.stdout.write(JSON.stringify({paths: calls.map(call => call.path),
        enabled: model.manualItems.some(item => item.enabled), error: model.phase2EvidenceError}));
})();
""")
    assert result == {"paths": ["/ui-api/phase2-evidence/prepare"], "enabled": False,
                      "error": "Calibration needs information"}


def test_changing_a_review_selection_removes_its_criterion_and_confirmation():
    result = run_javascript(PHASE2_CONFIRMATION + """
(async () => {
    await model.applyPhase2Evidence(candidate);
    model.invalidatePhase2Review(candidate, true);
    process.stdout.write(JSON.stringify({enabled: model.manualItems.some(item => item.enabled),
        assay: candidate.assayConfirmed, calibration: candidate.calibrationConfirmed, result: model.manualResult}));
})();
""")
    assert result == {"enabled": False, "assay": False, "calibration": False, "result": None}


def test_previous_variant_manual_evaluation_cannot_replace_the_new_variant_result():
    result = run_javascript(PHASE2_CONFIRMATION + """
(async () => {
    let finish;
    window.ArianeFrontend.api = {request: () => new Promise(resolve => {finish = resolve;})};
    const pending = model.evaluateManualEvidence();
    model.result = {gene: 'BRCA1', c_notation: 'c.1A>G', criteria: []};
    model.resetManualItems();
    finish({ok: true, json: async () => ({old: true})});
    await pending;
    process.stdout.write(JSON.stringify({result: model.manualResult, loading: model.manualLoading}));
})();
""")
    assert result == {"result": None, "loading": False}


def test_frontend_composition_rejects_duplicate_state_or_method_keys():
    result = run_javascript(
        """
let message = "";
try {
    window.ArianeFrontend.composeStrict([
        { name: "first", value: { shared: 1 } },
        { name: "second", value: { shared: 2 } },
    ]);
} catch (error) {
    message = error.message;
}
process.stdout.write(JSON.stringify({ message }));
"""
    )

    assert result["message"] == (
        "ARIANE frontend key collision: shared is defined by first and second"
    )


def test_complete_alpine_component_has_unique_expected_feature_methods():
    result = run_javascript(
        """
const component = ariane();
process.stdout.write(JSON.stringify({
    keyCount: Object.keys(component).length,
    methods: {
        classify: typeof component.classify,
        prefill: typeof component.prefillManualReviewFromResult,
        evaluate: typeof component.evaluateManualEvidence,
        resolvePs1: typeof component.resolveProteinPs1Reference,
        save: typeof component.saveManualReviewDraft,
    },
}));
"""
    )

    assert result["keyCount"] >= 160
    assert set(result["methods"].values()) == {"function"}


def test_release_metadata_updates_header_and_footer_without_retaining_a_stale_date():
    result = run_javascript(
        """
const ids = ["ariane-version", "ariane-footer-version", "ariane-release-date",
    "ariane-footer-release-date", "ariane-release-stage"];
const elements = Object.fromEntries(ids.map(id => [id, { textContent: "", hidden: true }]));
document.getElementById = id => elements[id] || null;
const component = ariane();
component.setAppRelease({
    version: "1.10.0",
    release_date: "2026-12-08",
    release_stage: "Phase 2 integration in progress",
});
const first = JSON.parse(JSON.stringify(elements));
component.setAppRelease({ version: "1.10.1" });
process.stdout.write(JSON.stringify({ first, second: elements, date: component.appReleaseDate }));
"""
    )

    first = result["first"]
    assert first["ariane-version"]["textContent"] == "v1.10.0"
    assert first["ariane-footer-version"]["textContent"] == "v1.10.0"
    for element_id in ("ariane-release-date", "ariane-footer-release-date"):
        assert first[element_id]["textContent"] == "Released 2026-12-08"
        assert first[element_id]["dateTime"] == "2026-12-08"
        assert first[element_id]["hidden"] is False
        assert result["second"][element_id]["textContent"] == ""
        assert result["second"][element_id]["hidden"] is True
    assert first["ariane-release-stage"]["textContent"] == "Phase 2 integration in progress"
    assert first["ariane-release-stage"]["hidden"] is False
    assert result["second"]["ariane-release-stage"]["hidden"] is True
    assert result["date"] == ""


def test_classification_prefills_but_does_not_enable_recommended_manual_review():
    result = run_javascript(
        """
(async () => {
    const component = ariane();
    component.resetManualItems();
    component.configuredGenes = [{ symbol: "BRCA1" }];
    component.gene = "BRCA1";
    component.c_notation = "c.4185G>A";
    window.fetch = async (path) => {
        if (path === "/ui-api/classify") return {
            ok: true,
            json: async () => ({
                gene: "BRCA1",
                c_notation: "c.4185G>A",
                p_notation: "p.(Gln1395=)",
                criteria: [],
                rna_review: {
                    recommended: true,
                    title: "Review RNA evidence",
                    source_url: "https://example.test/evidence",
                    manual_review_prefill: {
                        source_citation: "ST2",
                        source_references: ["PMID:1"],
                        table4_context: "Curated RNA evidence requires review.",
                    },
                },
            }),
        };
        if (path === "/ui-api/manual-evidence/status") return {
            ok: true,
            json: async () => ({ criteria: [] }),
        };
        throw new Error(`Unexpected request: ${path}`);
    };
    await component.classify();
    await new Promise(resolve => setImmediate(resolve));
    const item = component.manualItems.find(value => value.code === "PVS1_RNA");
    process.stdout.write(JSON.stringify({
        classificationLoaded: component.result?.gene === "BRCA1",
        reviewOpen: component.manualReviewOpen,
        enabled: item.enabled,
        citation: item.evidence.source_citation,
        notes: item.notes,
        references: item.references,
    }));
})().catch(error => { console.error(error); process.exit(1); });
"""
    )

    assert result == {
        "classificationLoaded": True,
        "reviewOpen": True,
        "enabled": False,
        "citation": "ST2",
        "notes": "Curated RNA evidence requires review.",
        "references": "ST2\nPMID:1\nhttps://example.test/evidence",
    }


def test_initiation_review_prefills_table4_facts_without_enabling_criterion():
    result = run_javascript(
        """
const component = ariane();
component.resetManualItems();
component.result = {
    gene: "BRCA2",
    c_notation: "c.1A>G",
    p_notation: "p.(Met1?)",
    criteria: [],
    initiation_review: {
        recommended: true,
        source_url: "https://example.test/GN097",
        manual_review_prefill: {
            met1_loss_confirmed: true,
            assessed_gene: "BRCA2",
            assessed_c_notation: "c.1A>G",
            assessed_p_notation: "p.(Met1?)",
            reference_transcript: "NM_000059.4",
            table4_code: "PVS1",
            table4_exon: "E2",
            curated_strength: "Very Strong",
            alternative_start_assessed: "yes",
            alternative_start_conclusion: "no_known_alternative_start",
            nearest_alternative_start: "p.Met124",
            upstream_pathogenic_evidence: "yes",
            functional_domain_impact: "not_applicable",
            appendix_figure: "Appendix D Figure 5",
            initiation_flowchart_rationale: "Table 4 and Appendix D Figure 5 assign PVS1.",
            source_citation: "ENIGMA Table 4 v1.2",
            source_references: ["Appendix D Figure 5"],
        },
    },
};
component.prefillManualReviewFromResult();
const item = component.manualItems.find(value => value.code === "PVS1_INIT");
process.stdout.write(JSON.stringify({
    enabled: item.enabled,
    evidence: item.evidence,
    notes: item.notes,
    references: item.references,
}));
"""
    )

    assert result["enabled"] is False
    assert result["evidence"]["met1_loss_confirmed"] is True
    assert result["evidence"]["curated_strength"] == "Very Strong"
    assert result["evidence"]["alternative_start_assessed"] == "yes"
    assert result["evidence"]["nearest_alternative_start"] == "p.Met124"
    assert result["evidence"]["upstream_pathogenic_evidence"] == "yes"
    assert result["evidence"]["functional_domain_impact"] == "not_applicable"
    assert result["notes"] == "Table 4 and Appendix D Figure 5 assign PVS1."
    assert result["references"] == "ENIGMA Table 4 v1.2\nAppendix D Figure 5"


def test_manual_evidence_evaluation_uses_the_prefilled_form_payload():
    result = run_javascript(
        """
(async () => {
    const component = ariane();
    component.resetManualItems();
    component.result = {
        gene: "BRCA1",
        c_notation: "c.4185G>A",
        p_notation: "p.(Gln1395=)",
        criteria: [{ name: "PP4", applies: true }],
    };
    component.manualAssessor = "Reviewer 1";
    const pp1 = component.manualItems.find(value => value.code === "PP1");
    pp1.enabled = true;
    pp1.evidence.likelihood_ratio = 2.08;
    pp1.notes = "Segregation review";
    pp1.references = "PMID:1\\nPMID:2";
    let submitted = null;
    window.fetch = async (path, options) => {
        if (path !== "/ui-api/manual-evidence/evaluate") {
            throw new Error(`Unexpected request: ${path}`);
        }
        submitted = JSON.parse(options.body);
        return {
            ok: true,
            json: async () => ({ predicted_class: 4, total_points: 6 }),
        };
    };
    await component.evaluateManualEvidence();
    const submittedPp1 = submitted.manual_criteria.find(value => value.code === "PP1");
    process.stdout.write(JSON.stringify({
        resultClass: component.manualResult.predicted_class,
        assessor: submitted.assessor,
        variant: submitted.variant_context,
        criterion: submittedPp1,
    }));
})().catch(error => { console.error(error); process.exit(1); });
"""
    )

    assert result["resultClass"] == 4
    assert result["assessor"] == "Reviewer 1"
    assert result["variant"] == {
        "gene": "BRCA1",
        "c_notation": "c.4185G>A",
        "p_notation": "p.(Gln1395=)",
    }
    assert result["criterion"]["enabled"] is True
    assert result["criterion"]["evidence"]["likelihood_ratio"] == 2.08
    assert result["criterion"]["references"] == ["PMID:1", "PMID:2"]

def test_prediction_guidance_prefills_known_context_and_identifies_missing_source_data():
    result = run_javascript(FANCONI_SCENARIO + """
model.result = {gene: 'BRCA2', c_notation: 'c.9501G>C', p_notation: 'p.(Glu3167Asp)',
    reference_transcript: 'NM_000059.4', spliceai_audit: {score: 0.256}, criteria: [],
    rna_review: {recommended: true, review_basis: 'prediction', manual_review_prefill: {},
        what_to_test: ['Enter transcript products', 'Record assay details']},
    splice_ps1_review: {recommended: true, review_basis: 'prediction', what_to_test: ['Find a reference variant']}};
model.loadPhase2Evidence = () => Promise.resolve();
model.loadFanconiEvidence = () => Promise.resolve();
model.prefillManualReviewFromResult();
const forms = model.manualReviewRecommendations();
const rna = model.manualItems.find(item => item.code === 'PVS1_RNA');
const initiallySelected = rna.enabled;
model.enableManualCriterion('PVS1_RNA');
process.stdout.write(JSON.stringify({forms, transcript: rna.evidence.transcript_accession,
    initiallySelected, selectedAfterOpen: rna.enabled, result: rna.evidence.transcript_result_summary || null,
    strength: rna.evidence.curated_strength || null, conclusion: rna.evidence.rna_conclusion || null}));
""")
    assert result["transcript"] == "NM_000059.4"
    assert result["initiallySelected"] is False
    assert result["selectedAfterOpen"] is True
    assert result["result"] is result["strength"] is result["conclusion"] is None
    rna, splice = result["forms"]
    assert rna["status_label"] == splice["status_label"] == "Prediction only"
    assert rna["prediction_score"] == splice["prediction_score"] == "0.256"
    assert "No RNA assay result is prefilled" in rna["available"]
    assert "No reference P/LP variant is prefilled" in splice["available"]
    assert rna["steps"] == ["Enter transcript products", "Record assay details"]



WORKFLOW_SCENARIO = """
const model = ariane();
model.result = {gene: 'BRCA2', c_notation: 'c.9501G>C', reference_transcript: 'NM_000059.4',
    criteria: [{name: 'PP3', applies: true, strength: 'Supporting', points: 1}],
    rna_review: {recommended: true, review_basis: 'prediction'},
    splice_ps1_review: {recommended: true, review_basis: 'prediction'}};
model.resetManualItems();
model.refreshManualFormStatuses = async () => {};
model.phase2Candidates = [{selection: {key: 'functional-study'}}];
"""


def test_review_starts_with_available_study_and_keeps_predictions_optional():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.startReviewWorkflow();
process.stdout.write(JSON.stringify({step: model.reviewStep, active: model.reviewActiveForm,
    steps: model.reviewWorkflowSteps().map(item => item.id),
    optional: model.reviewAdditionalOptions().map(item => item.code),
    selected: model.manualItems.filter(item => item.enabled)}));
""")
    assert result == {"step": "functional", "active": "", "steps": ["functional", "result"],
                      "optional": [], "selected": []}


def test_experimental_rna_findings_precede_functional_and_reference_reviews():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.result.rna_review.review_basis = 'rna_result';
model.result.protein_ps1_review = {recommended: true, review_basis: 'reference_variant'};
model.startReviewWorkflow();
process.stdout.write(JSON.stringify({steps: model.reviewWorkflowSteps().map(item => item.id),
    step: model.reviewStep, active: model.reviewActiveForm}));
""")
    assert result == {"steps": ["PVS1_RNA", "functional", "PS1_PROTEIN", "result"],
                      "step": "PVS1_RNA", "active": "PVS1_RNA"}


def test_incomplete_optional_form_requires_completion_or_explicit_exclusion():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    model.goToReviewStep('additional');
    model.openReviewWorkflowForm('PVS1_RNA');
    const form = model.manualItems.find(item => item.code === 'PVS1_RNA');
    form.evidence.transcript_result_summary = 'Partial RNA notes';
    model.manualCriterionStatuses.PVS1_RNA = {status: 'incomplete', message: 'Enter the RNA assay details.'};
    await model.continueReviewWorkflow();
    const before = {active: model.reviewActiveForm, enabled: form.enabled, error: model.reviewWorkflowError};
    await model.continueReviewWorkflow(true);
    process.stdout.write(JSON.stringify({before, active: model.reviewActiveForm, enabled: form.enabled,
        summary: form.evidence.transcript_result_summary}));
})();
""")
    assert result == {"before": {"active": "PVS1_RNA", "enabled": True, "error": "Enter the RNA assay details."},
                      "active": "", "enabled": False, "summary": "Partial RNA notes"}


def test_finishing_a_review_without_added_evidence_retains_the_automatic_result():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    model.startReviewWorkflow();
    await model.continueReviewWorkflow();
    model.evaluateManualEvidence = () => { throw new Error('No manual criteria should be submitted'); };
    await model.finishReviewWorkflow();
    process.stdout.write(JSON.stringify({step: model.reviewStep, manualResult: model.manualResult,
        criteria: model.workingReviewCriteria(), selected: model.manualItems.some(item => item.enabled)}));
})();
""")
    assert result["step"] == "result"
    assert result["manualResult"] is None and not result["selected"]
    assert result["criteria"] == [{"name": "PP3", "applies": True, "strength": "Supporting", "points": 1,
                                   "evidence_origin": "automatic"}]


def test_finishing_returns_to_incomplete_evidence_instead_of_silently_excluding_it():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    model.goToReviewStep('additional');
    const form = model.manualItems.find(item => item.code === 'PS1_SPLICE');
    form.enabled = true;
    form.evidence.reference_variant = 'c.9501G>A';
    model.manualCriterionStatuses.PS1_SPLICE = {status: 'incomplete', message: 'Confirm the reference classification.'};
    await model.finishReviewWorkflow();
    process.stdout.write(JSON.stringify({step: model.reviewStep, active: model.reviewActiveForm,
        enabled: form.enabled, reference: form.evidence.reference_variant, error: model.reviewWorkflowError}));
})();
""")
    assert result == {"step": "additional", "active": "PS1_SPLICE", "enabled": True,
                      "reference": "c.9501G>A", "error": "Confirm the reference classification."}


def test_working_criteria_use_the_backend_combination_after_interactions():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    const form = model.manualItems.find(item => item.code === 'PVS1_RNA');
    form.enabled = true;
    model.manualCriterionStatuses.PVS1_RNA = {status: 'ready'};
    model.evaluateManualEvidence = async () => {model.manualResult = {total_points: 8, effective_criteria: [
        {name: 'PVS1_RNA', applies: true, points: 8, strength: 'Very Strong', evidence_origin: 'user_review'}]};};
    await model.finishReviewWorkflow();
    process.stdout.write(JSON.stringify({step: model.reviewStep, criteria: model.workingReviewCriteria()}));
})();
""")
    assert result["step"] == "result"
    assert [item["name"] for item in result["criteria"]] == ["PVS1_RNA"]


def test_changing_variant_while_finishing_does_not_open_a_stale_review_result():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    model.reviewStep = 'additional';
    model.manualItems.find(item => item.code === 'PS3').enabled = true;
    let resolve;
    model.refreshManualFormStatuses = () => new Promise(done => {resolve = done;});
    const pending = model.finishReviewWorkflow();
    model.result = {gene: 'BRCA1', c_notation: 'c.203T>G', criteria: []};
    model.resetManualItems();
    resolve();
    await pending;
    process.stdout.write(JSON.stringify({step: model.reviewStep, active: model.reviewActiveForm,
        manualResult: model.manualResult}));
})();
""")
    assert result == {"step": "", "active": "", "manualResult": None}



def test_returning_to_a_current_working_result_preserves_the_saved_review():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.manualResult = {total_points: 5, effective_criteria: []};
model.manualSavedRecord = {record_id: 'approved-record', status: 'approved'};
model.reviewStep = 'additional';
model.evaluateManualEvidence = () => {throw new Error('Unchanged results should not be recalculated');};
model.goToReviewStep('result');
process.stdout.write(JSON.stringify({step: model.reviewStep, record: model.manualSavedRecord.record_id}));
""")
    assert result == {"step": "result", "record": "approved-record"}



@pytest.mark.parametrize("basis, has_source, additional", [
    ("prediction", False, []),
    ("variant_context", False, []),
    ("none", False, []),
    ("unknown", False, []),
    ("publication_references", True, ["PVS1_RNA"]),
    ("source_context", True, ["PVS1_RNA"]),
    ("rna_result", True, []),
])
def test_review_offers_prefill_forms_only_when_source_information_exists(basis, has_source, additional):
    result = run_javascript(WORKFLOW_SCENARIO + f"model.result.rna_review.review_basis = {json.dumps(basis)};" + """
process.stdout.write(JSON.stringify({hasSource: model.manualReviewHasSource('PVS1_RNA'),
    recommended: model.isManualReviewRecommended('PVS1_RNA'),
    additional: model.reviewAdditionalOptions().map(item => item.code)}));
""")
    assert result == {"hasSource": has_source, "recommended": has_source, "additional": additional}


def test_actual_rna_findings_remain_prefilled_and_open_as_a_review_step():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.result.rna_review.review_basis = 'rna_result';
model.result.rna_review.manual_review_prefill = {transcript_result_summary: 'Reported exon skipping',
    source_citation: 'Curated RNA record', transcript_accession: 'NM_000059.4'};
model.loadPhase2Evidence = async () => {};
model.loadFanconiEvidence = async () => {};
model.prefillManualReviewFromResult();
model.startReviewWorkflow();
const form = model.manualItems.find(item => item.code === 'PVS1_RNA');
process.stdout.write(JSON.stringify({step: model.reviewStep, active: model.reviewActiveForm,
    enabled: form.enabled, findings: form.evidence.transcript_result_summary,
    source: form.evidence.source_citation}));
""")
    assert result == {"step": "PVS1_RNA", "active": "PVS1_RNA", "enabled": True,
                      "findings": "Reported exon skipping", "source": "Curated RNA record"}



def test_follow_up_is_offered_only_after_the_working_result_and_uses_retained_criteria():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.result.predicted_class = 3;
model.reviewStep = 'functional';
const before = model.reviewFollowUpRecommendations();
model.reviewStep = 'result';
const after = model.reviewFollowUpRecommendations().map(item => item.code);
model.manualResult = {predicted_class: 3, effective_criteria: [{name: 'PVS1_RNA', points: 8}],
    vus_explanation: {summary: 'Review independent evidence.'}};
process.stdout.write(JSON.stringify({before, after, withRna: model.reviewFollowUpRecommendations(),
    explanation: model.reviewFollowUpExplanation()}));
""")
    assert result == {"before": [], "after": ["PVS1_RNA", "PS1_SPLICE"], "withRna": [],
                      "explanation": "Review independent evidence."}


def test_resolving_the_variant_hides_original_prediction_based_requests():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.reviewStep = 'result';
model.result.predicted_class = 3;
model.manualResult = {predicted_class: 4, effective_criteria: [{name: 'PS3'}, {name: 'PP1'}]};
process.stdout.write(JSON.stringify({requests: model.reviewFollowUpRecommendations(),
    explanation: model.reviewFollowUpExplanation()}));
""")
    assert result == {"requests": [], "explanation": ""}


def test_old_history_response_does_not_appear_after_changing_the_variant():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    let resolve;
    window.ArianeFrontend.api = {request: () => new Promise(done => {resolve = done;})};
    const pending = model.loadReviewHistory();
    model.resetManualItems();
    model.result = {gene: 'BRCA1', c_notation: 'c.203T>G', p_notation: 'p.(Met68Arg)'};
    resolve({ok: true, json: async () => ({records: [{record_id: 'old-variant-approval'}]})});
    await pending;
    process.stdout.write(JSON.stringify({records: model.reviewHistory, loading: model.reviewHistoryLoading}));
})();
""")
    assert result == {"records": [], "loading": False}


def test_approval_discovery_does_not_apply_criteria_or_replace_the_current_result():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    window.ArianeFrontend.api = {request: async () => ({ok: true, json: async () => ({records: [
        {record_id: 'approved-1', approver_name: 'Test curator', criteria: [{code: 'PS3', applies: true,
            selected_strength: 'Strong'}]}]})})};
    await model.loadReviewHistory();
    process.stdout.write(JSON.stringify({count: model.reviewHistory.length,
        scope: model.reviewHistoryScope(model.reviewHistory[0]), result: model.manualResult,
        selected: model.manualItems.some(item => item.enabled)}));
})();
""")
    assert result == {"count": 1, "scope": "PS3 Strong", "result": None, "selected": False}



def test_first_review_click_waits_for_the_open_form_to_render_before_scrolling():
    result = run_javascript(WORKFLOW_SCENARIO + """
let afterRender;
let rendered = false;
const scrolled = [];
model.$nextTick = callback => {afterRender = callback;};
document.getElementById = id => ({querySelector: () => null, scrollIntoView: () => {
    if (!rendered) throw new Error('The review is still hidden');
    scrolled.push(id);
}});
model.startReviewWorkflow();
const before = [...scrolled];
rendered = true;
afterRender();
process.stdout.write(JSON.stringify({before, after: scrolled, step: model.reviewStep}));
""")
    assert result == {"before": [], "after": ["review-workflow"], "step": "functional"}


def test_last_available_source_goes_directly_to_the_result_without_an_empty_step():
    result = run_javascript(WORKFLOW_SCENARIO + """
(async () => {
    model.startReviewWorkflow();
    const label = model.reviewContinueLabel();
    await model.continueReviewWorkflow();
    const finalStep = model.reviewStep;
    model.openManualEvidenceEntry();
    process.stdout.write(JSON.stringify({label, finalStep, manualStep: model.reviewStep,
        manualEntryOpen: model.reviewOtherEvidenceOpen}));
})();
""")
    assert result == {"label": "View working result and next steps", "finalStep": "result",
                      "manualStep": "additional", "manualEntryOpen": True}


def test_source_references_still_offer_a_nonempty_additional_review_step():
    result = run_javascript(WORKFLOW_SCENARIO + """
model.result.rna_review.review_basis = 'publication_references';
process.stdout.write(JSON.stringify(model.reviewWorkflowSteps().map(item => item.id)));
""")
    assert result == ["functional", "additional", "result"]


def test_functional_category_and_publication_classification_remain_distinct():
    result = run_javascript(WORKFLOW_SCENARIO + """
const candidate = {measurement: {raw_records: [{source_final_class: 'VUS', source_total_points: '4'}]}};
const publication = model.phase2PublicationConclusion(candidate);
const readout = model.phase2ReadoutSummary({study: 'Huang 2025', category: 'Pathogenic Strong', score: -0.7983});
candidate.measurement.raw_records.push({source_final_class: 'Pathogenic', source_total_points: '10'});
process.stdout.write(JSON.stringify({publication, readout, conflict: model.phase2PublicationConclusion(candidate)}));
""")
    assert result["publication"] == {"classification": "VUS", "points": "4"}
    assert "functional evidence category Pathogenic Strong" in result["readout"]
    assert result["conflict"] is None
