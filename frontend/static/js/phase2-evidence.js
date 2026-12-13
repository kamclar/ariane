(function registerPhase2Evidence(namespace) {
    "use strict";

    namespace.phase2EvidenceState = () => ({
        phase2EvidenceStatus: "idle",
        phase2Candidates: [],
        phase2Baseline: null,
        phase2EvidenceMessage: "",
        phase2EvidenceError: "",
        phase2RequestId: 0,
        phase2PrefillLoading: false,
        phase2ManualEntryOpen: false,
        phase2Applying: false,
    });

    namespace.phase2EvidenceMethods = {
        resetPhase2Evidence() {
            this.phase2RequestId += 1;
            this.phase2EvidenceStatus = "idle";
            this.phase2Candidates = [];
            this.phase2Baseline = null;
            this.phase2EvidenceMessage = "";
            this.phase2EvidenceError = "";
            this.phase2PrefillLoading = false;
            this.phase2ManualEntryOpen = false;
            this.phase2Applying = false;
        },

        async loadPhase2Evidence() {
            if (!this.result) return;
            const requestId = ++this.phase2RequestId;
            this.phase2EvidenceStatus = "loading";
            this.phase2EvidenceError = "";
            this.phase2EvidenceMessage = "";
            try {
                const response = await namespace.api.request("/ui-api/phase2-evidence/query", {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ gene: this.result.gene, c_notation: this.result.c_notation }),
                });
                if (!response.ok) throw new Error("The evidence catalogue is unavailable.");
                const payload = await response.json();
                if (requestId !== this.phase2RequestId) return;
                if (!["ready", "not_configured", "unavailable"].includes(payload.status)) {
                    throw new Error("The evidence catalogue returned an unsupported format.");
                }
                if (payload.status === "ready" && payload.schema_version !== "2.0") {
                    throw new Error("The evidence catalogue returned an unsupported format.");
                }
                this.phase2EvidenceStatus = payload.status;
                this.phase2Candidates = (payload.candidates || []).map(candidate => ({
                    ...candidate,
                    calibrationChoice: this.phase2CalibrationRecommendation(candidate)?.calibration_id || "",
                    assayScope: candidate.review_defaults?.assay_scope || "",
                    assayConfirmed: false,
                    calibrationConfirmed: false,
                    table9ReviewSummary: "",
                    replacesFunctionalCriterion: false,
                }));
                this.phase2Baseline = payload.baseline || null;
                this.phase2EvidenceError = payload.message || "";
                if (this.phase2Candidates.length) this.manualReviewOpen = true;
            } catch (error) {
                if (requestId !== this.phase2RequestId) return;
                this.phase2EvidenceStatus = "unavailable";
                this.phase2Candidates = [];
                this.phase2EvidenceError = error.message || "The evidence catalogue is unavailable.";
            }
        },

        openPhase2Evidence() {
            if (!this.phase2Candidates.length && this.fanconiReview?.cases?.length) {
                this.enableManualCriterion("PM3");
                return;
            }
            this.manualReviewOpen = true;
            if (this.phase2Candidates.length) this.goToReviewStep("functional");
            window.requestAnimationFrame(() => {
                document.getElementById("phase2-evidence")?.scrollIntoView({
                    behavior: "smooth", block: "start",
                });
            });
        },

        phase2CalibrationRecommendation(candidate) {
            if (candidate.mapping?.status !== "exact_dna") return null;
            const primary = candidate.calibrations.filter(calibration =>
                calibration.primary === true && calibration.research_use_only === false &&
                calibration.private === false && !calibration.superseded_by &&
                calibration.has_published_replacement !== true
            );
            if (primary.length !== 1) return null;
            return this.phase2CalibrationProposal(candidate, primary[0]);
        },

        phase2CalibrationProposal(candidate, calibration) {
            if (candidate.mapping?.status !== "exact_dna" || !calibration ||
                calibration.private !== false || calibration.research_use_only !== false ||
                calibration.superseded_by || calibration.has_published_replacement === true) return null;
            const matches = this.phase2CalibrationMatches(calibration);
            if (matches.length !== 1 ||
                !calibration.sources?.methodSources?.length ||
                !calibration.sources?.thresholdSources?.length ||
                !calibration.sources?.evidenceSources?.length) return null;
            const range = matches[0];
            const conclusion = { PS3: "abnormal", BS3: "normal" }[range.reported_criterion];
            if (!conclusion || range.functional_classification !== conclusion) return null;
            const strength = (this.manualDefinition(range.reported_criterion).allowed_strengths || [])
                .find(value => value.toUpperCase().replaceAll(" ", "_") === range.reported_strength);
            if (!strength) return null;
            return {
                calibration_id: calibration.source_id,
                code: range.reported_criterion,
                strength,
                conclusion,
                label: this.phase2CalibrationLabel(calibration),
                reason: calibration.input_kind === "reported_assignment"
                    ? `Published functional assignment: ${range.reported_criterion} ${strength}.`
                    : `Designated as primary by MaveDB. Reported result: ${range.reported_criterion} ${strength}.`,
            };
        },

        phase2SelectedProposal(candidate) {
            return this.phase2CalibrationProposal(candidate,
                candidate.calibrations.find(item => item.source_id === candidate.calibrationChoice));
        },

        phase2BaseHasCriterion(candidate) {
            const code = this.phase2SelectedProposal(candidate)?.code;
            return (this.result?.criteria || []).some(item => item.name === code && item.applies);
        },

        phase2OpposingFunctionalCode(candidate) {
            return this.manualOpposingFunctionalCriterion(this.phase2SelectedProposal(candidate)?.code)?.name || "";
        },

        phase2Table9ReviewRequired(candidate) {
            return ["reviewed_no_code", "opposing_code"].includes(
                this.manualFunctionalSourceContext(this.phase2SelectedProposal(candidate)?.code).table9_lookup_status);
        },

        phase2ReviewReady(candidate) {
            return !!this.phase2SelectedProposal(candidate) && !this.phase2BaseHasCriterion(candidate) &&
                candidate.assayConfirmed === true && candidate.calibrationConfirmed === true &&
                ["protein_only", "combined_mrna_protein"].includes(candidate.assayScope) &&
                !!this.manualAssessor.trim() &&
                (!this.phase2Table9ReviewRequired(candidate) || !!candidate.table9ReviewSummary?.trim()) &&
                (!this.phase2OpposingFunctionalCode(candidate) || candidate.replacesFunctionalCriterion === true);
        },

        invalidatePhase2Review(candidate, selectionChanged = false) {
            if (selectionChanged) {
                candidate.assayConfirmed = false;
                candidate.calibrationConfirmed = false;
                candidate.table9ReviewSummary = "";
                candidate.replacesFunctionalCriterion = false;
            }
            for (const item of this.manualItems) {
                if (item.evidence.phase2_source?.snapshot?.candidate_selections?.some(
                    selection => selection.key === candidate.selection.key)) {
                    item.enabled = false;
                    item.evidence.curated_strength = "";
                    item.evidence.calibration_status = "not_reviewed";
                    item.evidence.pathogenic_and_benign_controls_confirmed = false;
                    item.evidence.functional_reviewed_by = "";
                }
            }
            this.manualResult = null;
            this.manualEvaluationRequestId += 1;
            this.manualLoading = false;
            this.manualSavedRecord = null;
            this.phase2EvidenceMessage = "";
        },

        async applyPhase2Evidence(candidate) {
            if (!this.phase2ReviewReady(candidate) || this.phase2Applying || this.phase2PrefillLoading || this.manualLoading) return;
            const requestId = this.phase2RequestId;
            this.phase2Applying = true;
            try {
                const proposal = this.phase2SelectedProposal(candidate);
                const reviewer = this.manualAssessor.trim();
                const scope = candidate.assayScope;
                if (!await this.prefillPhase2Evidence(candidate, proposal.code)) return;
                this.phase2EvidenceMessage = "";
                if (!this.phase2ReviewReady(candidate) || candidate.calibrationChoice !== proposal.calibration_id ||
                    reviewer !== this.manualAssessor.trim() || scope !== candidate.assayScope) return;
                const item = this.manualItems.find(value => value.code === proposal.code);
                Object.assign(item.evidence, {
                    assay_scope: scope,
                    assay_scope_source: candidate.review_defaults?.source_url || "",
                    functional_conclusion: proposal.conclusion,
                    curated_strength: proposal.strength,
                    calibration_status: "reviewed_under_enigma_vcep",
                    pathogenic_and_benign_controls_confirmed: true,
                    functional_reviewed_by: reviewer,
                    table9_review_summary: candidate.table9ReviewSummary || "",
                    replaces_functional_criterion: candidate.replacesFunctionalCriterion === true,
                });
                item.enabled = true;
                await this.refreshManualFormStatuses();
                if (requestId !== this.phase2RequestId || !this.phase2ReviewReady(candidate) || !item.enabled) return;
                if (this.manualStatusError || this.manualCriterionStatus(proposal.code).status !== "ready") {
                    item.enabled = false;
                    this.phase2EvidenceError = this.manualStatusError || this.manualCriterionStatus(proposal.code).message;
                    return;
                }
                await this.evaluateManualEvidence();
                if (requestId !== this.phase2RequestId) return;
                this.phase2EvidenceMessage = this.manualError || "";
                if (this.manualResult && !this.reviewStep) window.requestAnimationFrame(() => {
                    document.getElementById("manual-amended-result")?.scrollIntoView({ behavior: "smooth", block: "start" });
                });
            } finally {
                if (requestId === this.phase2RequestId) this.phase2Applying = false;
            }
        },

        phase2CalibrationLabel(calibration) {
            const flags = [];
            if (calibration.research_use_only === true) flags.push("research use only");
            if (calibration.research_use_only == null) flags.push("use status not reported");
            if (calibration.superseded_by) {
                flags.push(calibration.has_published_replacement ? "superseded" : "replacement recorded");
            }
            if (calibration.primary) flags.push(calibration.input_kind === "reported_assignment"
                ? "publication framework" : "source primary");
            return `${calibration.title} [${calibration.source_id.slice(-8)}]` +
                (flags.length ? ` (${flags.join(", ")})` : "");
        },

        phase2CalibrationMatches(calibration) {
            return calibration.matching_results || calibration.matching_ranges || [];
        },

        phase2PublicationConclusion(candidate) {
            const records = (candidate.measurement.raw_records || []).filter(record =>
                record.source_final_class && !["-", "NA", "N/A"].includes(record.source_final_class));
            const conclusions = new Map(records.map(record => [
                `${record.source_final_class}:${record.source_total_points}`, record,
            ]));
            if (conclusions.size !== 1) return null;
            const record = [...conclusions.values()][0];
            return {classification: record.source_final_class, points: record.source_total_points};
        },

        phase2ReadoutSummary(readout) {
            if (readout.score == null && ["", "-", "NA", "N/A"].includes(readout.category)) {
                return `${readout.study}: result not reported`;
            }
            const score = readout.score == null ? "score not reported" : `score ${readout.score.toPrecision(4)}`;
            return `${readout.study}: functional evidence category ${readout.category}; ${score}` +
                (readout.excluded_reason ? ` (${readout.excluded_reason})` : "");
        },

        phase2RangeSummary(calibration) {
            const matches = this.phase2CalibrationMatches(calibration);
            if (!matches.length) return calibration.input_kind === "reported_assignment"
                ? "No PS3/BS3 proposal from the published results." : "Score outside the reported ranges.";
            return matches.map(range => {
                const parts = [range.label];
                const code = range.reported_criterion;
                const strength = (range.reported_strength || "").toLowerCase().split("_")
                    .map(word => word.charAt(0).toUpperCase() + word.slice(1)).join(" ");
                if (code && !(range.label === code || range.label.startsWith(`${code} `))) {
                    parts.push([code, strength].filter(Boolean).join(" "));
                }
                if (range.reported_points != null && !range.label.includes(`(${range.reported_points})`)) {
                    parts.push(`${range.reported_points} points`);
                }
                return parts.filter(Boolean).join("; ");
            }).join(" | ");
        },

        phase2CalibrationSources(calibration) {
            const labels = { thresholdSources: "Thresholds", methodSources: "Method", evidenceSources: "Evidence" };
            return Object.entries(calibration.sources || {})
                .filter(([, values]) => values.length)
                .map(([kind, values]) => `${labels[kind] || kind}: ${values.join(", ")}`).join("; ");
        },

        async prefillPhase2Evidence(candidate, code) {
            const calibration = candidate.calibrations.find(item => item.source_id === candidate.calibrationChoice);
            if (!calibration || this.phase2PrefillLoading) return;
            const requestId = this.phase2RequestId;
            this.phase2PrefillLoading = true;
            this.phase2EvidenceError = "";
            try {
                const response = await namespace.api.request("/ui-api/phase2-evidence/prepare", {
                    method: "POST",
                    headers: { "Content-Type": "application/json" },
                    body: JSON.stringify({ baseline: this.phase2Baseline, candidate_key: candidate.selection.key }),
                });
                const snapshotJson = await response.text();
                const payload = JSON.parse(snapshotJson);
                if (requestId !== this.phase2RequestId) return;
                if (!response.ok) {
                    throw new Error(payload.detail || "The source data could not be copied to the form.");
                }
                if (payload.schema_version !== "2.0") throw new Error("Unsupported source snapshot format.");
                if (candidate.calibrationChoice !== calibration.source_id) return;
                const offered = payload.manual_criteria.find(value => value.code === code);
                if (!offered) throw new Error("The requested review form is unavailable.");
                const conclusions = [...new Set(this.phase2CalibrationMatches(calibration)
                    .map(value => value.functional_classification))];
                const item = this.prefillManualCriterion({ ...offered, evidence: {
                    ...offered.evidence,
                    functional_conclusion: conclusions.length === 1 && ["normal", "abnormal"].includes(conclusions[0])
                        ? conclusions[0] : "",
                    calibration_summary: `${this.phase2CalibrationLabel(calibration)}; ` +
                        `${this.phase2RangeSummary(calibration)}; source: ${calibration.source_id}`,
                    phase2_source: { snapshot: payload, snapshot_json: snapshotJson, calibration_id: calibration.source_id },
                } });
                if (!item) throw new Error("The requested review form is unavailable.");
                this.manualReviewOpen = true;
                this.phase2EvidenceMessage = `${code} details updated. Review the form before selecting the criterion.`;
                void this.refreshManualFormStatuses();
                return true;
            } catch (error) {
                if (requestId === this.phase2RequestId) this.phase2EvidenceError = error.message;
            } finally {
                if (requestId === this.phase2RequestId) this.phase2PrefillLoading = false;
            }
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
