(function registerReviewWorkflow(namespace) {
    "use strict";

    const SOURCE_BASES = new Set(["rna_result", "reference_variant", "case_records"]);

    namespace.reviewWorkflowState = () => ({
        reviewStep: "",
        reviewActiveForm: "",
        reviewOtherEvidenceOpen: false,
        reviewWorkflowError: "",
    });

    namespace.reviewWorkflowMethods = {
        resetReviewWorkflow() {
            Object.assign(this, namespace.reviewWorkflowState());
        },

        reviewWorkflowSteps() {
            const sources = this.manualReviewRecommendations().filter(item => SOURCE_BASES.has(item.basis));
            const steps = sources.filter(item => item.code === "PVS1_RNA")
                .map(item => ({id: item.code, title: item.title}));
            if (this.phase2Candidates.length) steps.push({id: "functional", title: "Functional evidence"});
            steps.push(...sources.filter(item => item.code !== "PVS1_RNA")
                .map(item => ({id: item.code, title: item.title})));
            return [...steps, {id: "additional", title: "Additional evidence"}, {id: "result", title: "Working result"}];
        },

        reviewAdditionalOptions() {
            return this.manualReviewRecommendations().filter(item => item.has_source && !SOURCE_BASES.has(item.basis));
        },

        reviewWorkflowIntroduction() {
            const first = this.reviewWorkflowSteps()[0];
            return first.id === "additional"
                ? "Add any RNA, clinical or family evidence you have, then calculate the working result."
                : `Start with ${first.title.toLowerCase()}. Then add any further evidence and calculate the working result.`;
        },

        reviewWorkflowBusy() {
            return this.manualLoading || this.manualStatusLoading || this.phase2Applying || this.phase2PrefillLoading;
        },

        startReviewWorkflow() {
            this.goToReviewStep(this.reviewStep || this.reviewWorkflowSteps()[0].id);
        },

        goToReviewStep(id) {
            if (this.reviewWorkflowBusy()) return;
            if (id === "result") {
                this.manualReviewOpen = true;
                if (this.manualResult) {
                    this.reviewStep = "result";
                    this.reviewActiveForm = "";
                    this.scrollToReviewWorkflow();
                } else void this.finishReviewWorkflow();
                return;
            }
            this.reviewStep = id;
            this.reviewActiveForm = "";
            this.reviewOtherEvidenceOpen = false;
            this.reviewWorkflowError = "";
            this.manualReviewOpen = true;
            if (!["functional", "additional"].includes(id)) this.openReviewWorkflowForm(id);
            this.scrollToReviewWorkflow();
        },

        scrollToReviewWorkflow() {
            window.requestAnimationFrame(() => {
                const section = document.getElementById("review-workflow");
                section?.scrollIntoView({behavior: "smooth", block: "start"});
                section?.querySelector(".review-step-title")?.focus({preventScroll: true});
            });
        },

        openReviewWorkflowForm(code) {
            this.reviewActiveForm = code;
            this.reviewOtherEvidenceOpen = false;
            this.enableManualCriterion(code);
        },

        reviewVisibleGroups() {
            const groups = this.manualReviewGroups();
            return this.reviewActiveForm
                ? groups.map(group => ({...group, items: group.items.filter(item => item.code === this.reviewActiveForm)}))
                    .filter(group => group.items.length)
                : groups;
        },

        invalidateManualResult() {
            this.manualResult = null;
            this.manualSavedRecord = null;
            this.manualEvaluationRequestId += 1;
            this.manualLoading = false;
            this.reviewWorkflowError = "";
        },

        skipReviewForm() {
            const item = this.manualItems.find(value => value.code === this.reviewActiveForm);
            if (item?.enabled) {
                item.enabled = false;
                this.invalidateManualResult();
            }
            this.reviewActiveForm = "";
            this.reviewWorkflowError = "";
        },

        async continueReviewWorkflow(skip = false) {
            if (this.reviewWorkflowBusy()) return;
            const id = this.reviewStep;
            if (skip) this.skipReviewForm();
            else if (this.reviewActiveForm) {
                await this.refreshManualFormStatuses();
                if (this.reviewStep !== id) return;
                const item = this.manualItems.find(value => value.code === this.reviewActiveForm);
                if (this.manualStatusError || (item?.enabled && this.manualCriterionStatus(item.code).status !== "ready")) {
                    this.reviewWorkflowError = this.manualStatusError || this.manualCriterionStatus(item.code).message;
                    return;
                }
                this.reviewActiveForm = "";
            }
            if (id === "additional") return;
            const steps = this.reviewWorkflowSteps();
            this.goToReviewStep(steps[steps.findIndex(step => step.id === id) + 1].id);
        },

        async finishReviewWorkflow() {
            if (this.reviewWorkflowBusy()) return;
            const variant = this.result;
            const enabled = this.manualItems.filter(item => item.enabled);
            if (enabled.length) {
                await this.refreshManualFormStatuses();
                if (this.result !== variant) return;
                const incomplete = enabled.find(item => this.manualCriterionStatus(item.code).status !== "ready");
                if (this.manualStatusError || incomplete) {
                    if (incomplete) {
                        this.reviewStep = "additional";
                        this.openReviewWorkflowForm(incomplete.code);
                    }
                    this.reviewWorkflowError = this.manualStatusError || this.manualCriterionStatus(incomplete.code).message;
                    return;
                }
                await this.evaluateManualEvidence();
                if (this.result !== variant || !this.manualResult) return;
            }
            if (!enabled.length) {
                this.manualResult = null;
                this.manualSavedRecord = null;
            }
            this.reviewStep = "result";
            this.reviewActiveForm = "";
            this.reviewWorkflowError = "";
            this.scrollToReviewWorkflow();
        },

        workingReviewCriteria() {
            return this.manualResult?.effective_criteria || (this.result?.criteria || [])
                .filter(item => item.applies).map(item => ({...item, evidence_origin: "automatic"}));
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
