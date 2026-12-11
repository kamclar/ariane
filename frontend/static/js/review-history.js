(function registerReviewHistory(namespace) {
    "use strict";

    namespace.reviewHistoryState = () => ({
        reviewHistory: [],
        reviewHistoryLoading: false,
        reviewHistoryError: "",
        reviewHistoryRequestId: 0,
    });

    namespace.reviewHistoryMethods = {
        resetReviewHistory() {
            this.reviewHistoryRequestId += 1;
            this.reviewHistory = [];
            this.reviewHistoryLoading = false;
            this.reviewHistoryError = "";
        },

        async loadReviewHistory() {
            if (!this.result) return;
            const requestId = ++this.reviewHistoryRequestId;
            this.reviewHistoryLoading = true;
            this.reviewHistoryError = "";
            try {
                const response = await namespace.api.request("/ui-api/review-history/approved", {
                    method: "POST",
                    headers: {"Content-Type": "application/json"},
                    body: JSON.stringify({gene: this.result.gene, c_notation: this.result.c_notation,
                        p_notation: this.result.p_notation}),
                });
                if (!response.ok) throw new Error("Previous approvals could not be checked.");
                const payload = await response.json();
                if (requestId === this.reviewHistoryRequestId) this.reviewHistory = payload.records || [];
            } catch (error) {
                if (requestId === this.reviewHistoryRequestId) this.reviewHistoryError = error.message;
            } finally {
                if (requestId === this.reviewHistoryRequestId) this.reviewHistoryLoading = false;
            }
        },

        reviewHistoryScope(record) {
            const criteria = record.criteria.map(item => [item.code,
                item.applies ? item.selected_strength : "threshold not met",
                item.included === false ? "(not counted)" : ""].filter(Boolean).join(" "));
            return criteria.length ? criteria.join(", ") : "Variant evidence and classification";
        },

        reviewHistoryDate(value) {
            const date = new Date(value);
            return Number.isNaN(date.getTime()) ? value : date.toISOString().slice(0, 10);
        },
    };
})(window.ArianeFrontend = window.ArianeFrontend || {});
