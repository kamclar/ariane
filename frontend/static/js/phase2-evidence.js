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
                    ...candidate, calibrationChoice: "",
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
            this.manualReviewOpen = true;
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
            const calibration = primary[0];
            if (calibration.matching_ranges.length !== 1 ||
                !calibration.sources?.methodSources?.length ||
                !calibration.sources?.thresholdSources?.length ||
                !calibration.sources?.evidenceSources?.length) return null;
            const range = calibration.matching_ranges[0];
            const conclusion = { PS3: "abnormal", BS3: "normal" }[range.reported_criterion];
            if (!conclusion || range.functional_classification !== conclusion) return null;
            const strength = (this.manualDefinition(range.reported_criterion).allowed_strengths || [])
                .find(value => value.toUpperCase().replaceAll(" ", "_") === range.reported_strength);
            if (!strength) return null;
            return {
                calibration_id: calibration.source_id,
                label: this.phase2CalibrationLabel(calibration),
                reason: `Designated as primary by MaveDB. Reported result: ${range.reported_criterion} ${strength}.`,
            };
        },

        phase2CalibrationLabel(calibration) {
            const flags = [];
            if (calibration.research_use_only === true) flags.push("research use only");
            if (calibration.research_use_only == null) flags.push("use status not reported");
            if (calibration.superseded_by) {
                flags.push(calibration.has_published_replacement ? "superseded" : "replacement recorded");
            }
            if (calibration.primary) flags.push("source primary");
            return `${calibration.title} [${calibration.source_id.slice(-8)}]` +
                (flags.length ? ` (${flags.join(", ")})` : "");
        },

        phase2RangeSummary(calibration) {
            const matches = calibration.matching_ranges || [];
            if (!matches.length) return "Score outside the reported ranges.";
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
                const payload = await response.json();
                if (requestId !== this.phase2RequestId) return;
                if (!response.ok) {
                    throw new Error(payload.detail || "The source data could not be copied to the form.");
                }
                if (payload.schema_version !== "2.0") throw new Error("Unsupported source snapshot format.");
                if (candidate.calibrationChoice !== calibration.source_id) return;
                const item = this.manualItems.find(value => value.code === code);
                const offered = payload.manual_criteria.find(value => value.code === code);
                if (!item || !offered) throw new Error("The requested review form is unavailable.");
                const conclusions = [...new Set(calibration.matching_ranges.map(value => value.functional_classification))];
                item.evidence = {
                    ...item.evidence, ...offered.evidence,
                    functional_conclusion: conclusions.length === 1 && ["normal", "abnormal"].includes(conclusions[0])
                        ? conclusions[0] : "",
                    calibration_summary: `${this.phase2CalibrationLabel(calibration)}; ` +
                        `${this.phase2RangeSummary(calibration)}; source: ${calibration.source_id}`,
                    phase2_source: { snapshot: payload, calibration_id: calibration.source_id },
                };
                item.enabled = false;
                item.notes = [item.notes, offered.notes].filter(Boolean).join("\n");
                item.references = [...new Set([...item.references.split(/\r?\n/), ...offered.references])]
                    .filter(Boolean).join("\n");
                this.manualResult = null;
                this.manualSavedRecord = null;
                this.manualReviewOpen = true;
                this.phase2EvidenceMessage = `${code} details updated. Review the form before selecting the criterion.`;
                void this.refreshManualFormStatuses();
            } catch (error) {
                if (requestId === this.phase2RequestId) this.phase2EvidenceError = error.message;
            } finally {
                if (requestId === this.phase2RequestId) this.phase2PrefillLoading = false;
            }
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
