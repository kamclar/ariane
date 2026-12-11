(function registerReviewFollowUp(namespace) {
    "use strict";

    const REQUESTS = {
        PVS1_RNA: {
            title: "RNA findings",
            request: "Check for published RNA findings. If transcript evidence is unavailable, an RNA assay could address the predicted splice effect.",
            purpose: "Identify transcript products and the amount of functional transcript remaining.",
            criterion: "PVS1 (RNA), subject to the observed transcript effect and ENIGMA eligibility.",
        },
        PS1_SPLICE: {
            title: "Reference variant for splice comparison",
            request: "Find a known Pathogenic/Likely Pathogenic reference variant with a documented matching splice effect.",
            purpose: "Establish whether the assessed and reference variants affect the same splice event.",
            criterion: "PS1 (splice), after reference classification and splice-effect checks.",
        },
        PS1_PROTEIN: {
            title: "Reference variant assessment",
            request: "Review the available reference variant and complete the remaining classification, splice and dependency checks.",
            purpose: "Establish whether the reference evidence can support the same protein consequence.",
            criterion: "PS1, after the reference and dependency checks.",
        },
        PVS1_INIT: {
            title: "Alternative translation initiation",
            request: "Complete the alternative-start and functional-domain assessment using the linked ENIGMA initiation flowchart.",
            purpose: "Determine the consequence of the initiation-codon change.",
            criterion: "PVS1 initiation evidence at the strength supported by the flowchart.",
        },
        PM3: {
            title: "Reported Fanconi anemia cases",
            request: "Review the published case records, the other allele and the evidence for phase.",
            purpose: "Determine whether the reported observations meet the PM3 conditions.",
            criterion: "PM3 at the strength supported by the eligible observations.",
        },
    };

    namespace.reviewFollowUpMethods = {
        reviewFollowUpExplanation() {
            const current = this.manualResult || this.result;
            return Number(current?.predicted_class) === 3 ? current?.vus_explanation?.summary || "" : "";
        },
        reviewFollowUpRecommendations() {
            if (this.reviewStep !== "result") return [];
            const current = this.manualResult || this.result;
            const conflicts = (current?.evidence_interactions || []).some(item => item.review_required);
            if (Number(current?.predicted_class) !== 3 && !conflicts) return [];
            const codes = new Set(this.workingReviewCriteria().map(item => item.name));
            const hasRna = codes.has("PVS1_RNA") || codes.has("BP7_RNA");
            return this.manualReviewRecommendations().filter(item => {
                if (codes.has(item.code)) return false;
                if (["PVS1_RNA", "PS1_SPLICE", "PS1_PROTEIN"].includes(item.code) && hasRna) return false;
                if (["PS1_SPLICE", "PS1_PROTEIN"].includes(item.code) && codes.has("PS1")) return false;
                return item.code !== "PVS1_INIT" || !(codes.has("PVS1") || hasRna);
            }).map(item => ({...item, ...REQUESTS[item.code],
                request: item.has_source ? item.next_step : REQUESTS[item.code].request}));
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
