(function registerReviewGuidance(namespace) {
    "use strict";

    const REVIEW_SOURCE_BASES = new Set([
        "rna_result", "publication_references", "reference_variant", "source_context", "case_records",
    ]);

    const REVIEW_BASIS_LABELS = {
        rna_result: "RNA findings available",
        publication_references: "Publication references available",
        reference_variant: "Reference variant available",
        source_context: "Source context available",
        case_records: "Case records available",
        prediction: "Prediction only",
        variant_context: "Variant annotation",
    };

    const REVIEW_GUIDES = {
        PVS1_RNA: {
            title: "RNA review",
            next_step: "Use an RNA study or laboratory report to complete the transcript and assay details.",
            available: {
                rna_result: "RNA findings and their sources are prefilled.",
                publication_references: "Publication references are prefilled. The RNA findings still need to be entered.",
                source_context: "Curated source information requires review. Complete the RNA findings from the source.",
                prediction: "A splice effect is predicted. No RNA assay result is prefilled.",
                variant_context: "The variant may affect splicing. No RNA assay result is prefilled.",
            },
        },
        PS1_SPLICE: {
            title: "Splice comparison",
            next_step: "Enter a known Pathogenic/Likely Pathogenic reference variant and compare the splice effects.",
            available: {
                prediction: "A splice effect is predicted. No reference P/LP variant is prefilled.",
                variant_context: "The variant may affect splicing. No reference P/LP variant is prefilled.",
            },
        },
        PS1_PROTEIN: {
            title: "Protein comparison",
            next_step: "Check the reference variant and complete the remaining splice and dependency checks.",
            available: {reference_variant: "A specific P/LP reference variant from ENIGMA ST7 is prefilled."},
        },
        PVS1_INIT: {
            title: "Start-codon review",
            next_step: "Check the affected start codon and the alternative-start assessment below.",
            available: {
                source_context: "The ENIGMA Table 4 initiation-codon context is prefilled.",
                variant_context: "The variant affects the initiation codon. Complete the alternative-start assessment.",
            },
        },
        PM3: {
            title: "Fanconi anemia cases",
            next_step: "Check the other allele, the phase of the variants and the reported clinical findings.",
            available: {case_records: "Published case records will be copied into the PM3 form when you open it."},
        },
    };

    namespace.reviewGuidanceMethods = {
        manualReviewRecommendations() {
            const recommendations = [];
            const add = (code, review) => {
                if (!review?.recommended || recommendations.some(item => item.code === code)) return;
                const guide = REVIEW_GUIDES[code];
                const basis = review.review_basis || "variant_context";
                const score = this.result?.spliceai_audit?.score;
                recommendations.push({
                    code,
                    basis,
                    has_source: REVIEW_SOURCE_BASES.has(basis),
                    title: guide.title,
                    priority: review.priority || "review",
                    reason: review.summary || review.title,
                    status_label: REVIEW_BASIS_LABELS[basis] || "Review context",
                    available: guide.available[basis] || "Review the source information below.",
                    next_step: guide.next_step,
                    steps: review.what_to_test || review.what_to_check || [],
                    reasons: review.reasons || [],
                    limitations: review.limitations || "",
                    source_url: review.source_url || this.manualDefinition(code).source_url || "",
                    candidates: review.candidates || [],
                    prediction_score: ["PVS1_RNA", "PS1_SPLICE"].includes(code) && Number.isFinite(score)
                        ? score.toFixed(3) : "",
                });
            };
            add("PVS1_RNA", this.result?.rna_review);
            add("PVS1_INIT", this.result?.initiation_review);
            add("PS1_SPLICE", this.result?.splice_ps1_review);
            add("PS1_PROTEIN", this.result?.protein_ps1_review);
            if (this.fanconiReview?.cases?.length) {
                add("PM3", { recommended: true, review_basis: "case_records", what_to_test: [
                    "Check the assessed variant and the reported other allele.",
                    "Record whether the alleles are in trans and review the classification of the other allele.",
                    "Review the reported clinical findings and determine the applicable PM3 evidence points.",
                ] });
            }
            return recommendations;
        },

        manualReviewHasSource(code) {
            return this.manualReviewRecommendation(code)?.has_source === true;
        },

        manualReviewRecommendation(code) {
            return this.manualReviewRecommendations().find(item => item.code === code);
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
