"""Normalize one variant, acquire evidence, and execute the classification DAG."""

from __future__ import annotations

import asyncio
from dataclasses import dataclass
import json
import logging
from typing import Any, Callable, Mapping

from backend.classification_dag import (
    ClassificationRequest,
    DagNodeExecutionError,
    NormalizedVariant,
    ProviderDependencies,
    execute_classification_request,
)
from backend.classification_dag.runtime import ClassificationExecution
from backend.infrastructure.health import DataHealthRegistry
from backend.lookups import clingen, clinvar
from backend.infrastructure.lookup_execution import lookup_or_unavailable
from backend.policy.classification_scope import automatic_classification_scope
from backend.variant_processing.variant_input import NormalizedVariantInput, normalize_variant_input
from backend.variant_processing.variant_type import infer_variant_type
from backend.services.classification_completeness import first_required_evidence_gap


LOGGER = logging.getLogger("ariane.evidence_orchestration")

_EXTERNAL_WARNING_PREFIXES = (
    "ClinVar lookup returned more than one possible record",
    "ClinVar comparison is temporarily unavailable.",
    "ClinGen ERepo comparison is temporarily unavailable.",
)


def refreshed_external_warnings(
    existing: list[str],
    *,
    clinvar: Mapping[str, Any],
    clingen: Mapping[str, Any],
) -> list[str]:
    """Replace, rather than accumulate, volatile external-source warnings."""
    warnings = [
        warning
        for warning in existing
        if not warning.startswith(_EXTERNAL_WARNING_PREFIXES)
    ]
    if clinvar.get("status") == "ambiguous":
        warnings.append(
            "ClinVar lookup returned more than one possible record for the assessed "
            "variant; no external ClinVar record was selected. Candidate IDs are "
            "retained in the audit data."
        )
    elif clinvar.get("status") not in {"ok", "not_found"}:
        warnings.append("ClinVar comparison is temporarily unavailable.")
    if clingen.get("status") not in {"ok", "not_found"}:
        warnings.append("ClinGen ERepo comparison is temporarily unavailable.")
    return warnings


class VariantPreparationError(ValueError):
    """The submitted variant cannot enter evidence acquisition."""

    def __init__(
        self,
        message: str,
        *,
        code: str = "variant_not_classifiable",
    ) -> None:
        self.code = code
        super().__init__(message)


class EvidenceExecutionError(RuntimeError):
    """The evidence or classification DAG failed closed."""

    def __init__(self, node_id: str, trace: tuple[Any, ...]):
        self.node_id = node_id
        self.trace = trace
        super().__init__(
            f"Classification could not complete at internal step {node_id}. "
            "No classification was returned; the failure was recorded for review."
        )


class RequiredEvidenceUnavailableError(RuntimeError):
    """A required evidence source could not produce a complete result."""

    def __init__(
        self,
        *,
        source: str,
        status: str,
        reason: str,
        retryable: bool,
    ) -> None:
        self.source = source
        self.status = status
        self.reason = reason
        self.retryable = retryable
        if source == "SpliceAI" and status == "no_grch38_coords":
            self.code = "spliceai_coordinates_unavailable"
        elif source == "SpliceAI" and retryable:
            self.code = "spliceai_temporarily_unavailable"
        elif source == "SpliceAI":
            self.code = "spliceai_result_unavailable"
        elif source == "BayesDel_noAF" and retryable:
            self.code = "bayesdel_temporarily_unavailable"
        elif source == "BayesDel_noAF":
            self.code = "bayesdel_result_unavailable"
        elif source == "gnomAD":
            self.code = "population_evidence_unavailable"
        elif source == "ENIGMA Appendix G population evidence":
            self.code = "structural_population_evidence_unavailable"
        elif source == "protein consequence" and status == "manual_review_required":
            self.code = "ptc_consequence_review_required"
        elif source == "protein consequence":
            self.code = "protein_interval_unavailable"
        else:
            self.code = "required_evidence_unavailable"
        if status == "manual_review_required":
            message = (
                "Automatic classification requires expert review of the "
                f"{source}: {reason}. No classification was returned."
            )
        else:
            message = (
                f"{source} is required for this automatic classification but is "
                f"unavailable ({status}): {reason}. No classification was returned."
            )
        super().__init__(message)


@dataclass(frozen=True)
class ClassificationCommand:
    gene: str
    c_notation: str
    p_notation: str = ""
    dup_type: str = "Unknown"


@dataclass(frozen=True)
class ExternalEvidenceDependencies:
    clinvar_lookup: Callable[..., Any]
    clingen_lookup: Callable[..., Any]

    @classmethod
    def production(cls) -> "ExternalEvidenceDependencies":
        return cls(
            clinvar_lookup=clinvar.clinvar_lookup,
            clingen_lookup=clingen.clingen_erepo_lookup,
        )


@dataclass(frozen=True)
class OrchestratedEvidence:
    command: ClassificationCommand
    normalized_input: NormalizedVariantInput
    variant: NormalizedVariant
    variant_type: str
    is_exon_cnv: bool
    execution: ClassificationExecution
    result: dict[str, Any]
    artifacts: Mapping[str, Any]
    clinvar: Mapping[str, Any]
    clingen: Mapping[str, Any]
    external_diagnostics: tuple[str, ...]


class EvidenceOrchestrationService:
    """Coordinate normalization, evidence providers, DAG execution and diagnostics."""

    def __init__(
        self,
        *,
        provider_dependencies: ProviderDependencies | None = None,
        external_dependencies: ExternalEvidenceDependencies | None = None,
        health: DataHealthRegistry | None = None,
    ) -> None:
        self.provider_dependencies = provider_dependencies
        self.external_dependencies = external_dependencies
        self.health = health

    def _external_dependencies(self) -> ExternalEvidenceDependencies:
        return self.external_dependencies or ExternalEvidenceDependencies.production()

    async def lookup_external(
        self,
        gene: str,
        c_notation: str,
    ) -> tuple[dict[str, Any], dict[str, Any], tuple[str, ...]]:
        """Acquire non-classifying comparison data independently of Module 1."""
        dependencies = self._external_dependencies()
        diagnostics: list[str] = []
        clinvar_result, clingen_result = await asyncio.gather(
            lookup_or_unavailable(
                dependencies.clinvar_lookup,
                {"status": "api_timeout", "error": "ClinVar lookup timed out"},
                "ClinVar",
                diagnostics,
                gene,
                c_notation,
            ),
            lookup_or_unavailable(
                dependencies.clingen_lookup,
                {
                    "status": "api_timeout",
                    "error": "ClinGen ERepo lookup timed out",
                },
                "ClinGen ERepo",
                diagnostics,
                gene,
                c_notation,
            ),
        )
        return dict(clinvar_result), dict(clingen_result), tuple(diagnostics)

    @staticmethod
    def prepare(
        command: ClassificationCommand,
    ) -> tuple[NormalizedVariantInput, NormalizedVariant]:
        try:
            normalized = normalize_variant_input(
                command.gene,
                command.c_notation,
                p_notation=command.p_notation or None,
            )
        except (ValueError, RuntimeError) as exc:
            raise VariantPreparationError(str(exc)) from exc
        variant_type = infer_variant_type(
            normalized.c_notation,
            normalized.p_notation,
        )
        scope = automatic_classification_scope(variant_type, normalized.c_notation)
        if variant_type == "duplication" and (
            (normalized.normalization_provenance or {}).get("duplication_reference_validation")
            != "exact_local_interval"
        ):
            raise VariantPreparationError(
                f"{normalized.gene} {normalized.c_notation}: The duplicated DNA "
                "interval could not be verified against both local reference "
                "assemblies. No classification was returned.",
                code="protein_consequence_unresolved",
            )
        if not scope.supported:
            raise VariantPreparationError(
                f"{normalized.gene} {normalized.c_notation}: {scope.reason}",
                code=scope.error_code,
            )
        variant = NormalizedVariant(
            gene=normalized.gene,
            reference_transcript=normalized.reference_transcript,
            c_notation=normalized.c_notation,
            p_notation=normalized.p_notation,
            variant_type=variant_type,
            submitted_notation=normalized.submitted_notation,
            normalization_source=normalized.normalization_source,
            consequence_status=normalized.consequence_status,
            normalization_provenance=normalized.normalization_provenance or {},
            protein_consequence_explanation=normalized.protein_consequence_explanation,
            assembly=normalized.assembly,
            genomic_notation=normalized.genomic_notation,
        )
        return normalized, variant

    async def orchestrate(self, command: ClassificationCommand) -> OrchestratedEvidence:
        normalized, variant = self.prepare(command)
        is_exon_cnv = variant.variant_type.lower() in {
            "exon_deletion",
            "exon_duplication",
        }
        request = ClassificationRequest(variant=variant, dup_type=command.dup_type)
        classification_task = execute_classification_request(
            request,
            dependencies=self.provider_dependencies,
        )
        external_task = self.lookup_external(variant.gene, variant.c_notation)
        try:
            execution, external = await asyncio.gather(
                classification_task,
                external_task,
            )
        except DagNodeExecutionError as exc:
            LOGGER.exception(
                "Classification DAG failed for %s at %s: %s; trace=%s",
                variant.variant_key,
                exc.node_id,
                exc,
                json.dumps(
                    [entry.as_dict() for entry in exc.trace],
                    ensure_ascii=True,
                    separators=(",", ":"),
                ),
            )
            raise EvidenceExecutionError(exc.node_id, exc.trace) from exc

        clinvar, clingen, external_diagnostics_tuple = external
        external_diagnostics = list(external_diagnostics_tuple)

        artifacts = dict(execution.provider_artifacts)
        self._require_complete_classification_evidence(
            variant,
            artifacts,
            classification_result=execution.result,
        )
        result = dict(execution.result)
        result["warnings"] = list(result.get("warnings", []))
        self._record_diagnostics(variant, execution, external_diagnostics)
        self._append_availability_warnings(
            result,
            artifacts,
            variant_type=variant.variant_type,
            is_exon_cnv=is_exon_cnv,
            clinvar=clinvar,
            clingen=clingen,
        )
        return OrchestratedEvidence(
            command=command,
            normalized_input=normalized,
            variant=variant,
            variant_type=variant.variant_type,
            is_exon_cnv=is_exon_cnv,
            execution=execution,
            result=result,
            artifacts=artifacts,
            clinvar=dict(clinvar),
            clingen=dict(clingen),
            external_diagnostics=tuple(external_diagnostics),
        )

    @staticmethod
    def _require_complete_classification_evidence(
        variant: NormalizedVariant,
        artifacts: Mapping[str, Any],
        *,
        classification_result: Mapping[str, Any] | None = None,
    ) -> None:
        criteria = (
            classification_result.get("criteria")
            if isinstance(classification_result, Mapping)
            else None
        )
        if isinstance(criteria, Mapping) and "BA1" in criteria:
            # BA1 is a terminal stand-alone benign classification.  Once its
            # complete population decision path has applied, unrelated
            # protein/splicing predictors cannot change the result and must
            # not turn it into an availability error.
            return
        gap = first_required_evidence_gap(variant, artifacts)
        if gap is None:
            return
        LOGGER.warning(
            "Required evidence unavailable for %s: source=%s; status=%s; reason=%s",
            variant.variant_key,
            gap.source,
            gap.status,
            gap.reason,
        )
        raise RequiredEvidenceUnavailableError(
            source=gap.source,
            status=gap.status,
            reason=gap.reason,
            retryable=gap.retryable,
        )

    @staticmethod
    def _record_diagnostics(
        variant: NormalizedVariant,
        execution: ClassificationExecution,
        external_diagnostics: list[str],
    ) -> None:
        if execution.trace:
            LOGGER.info(
                "Classification DAG execution: %s",
                json.dumps(
                    {
                        "variant": variant.variant_key,
                        **execution.audit_record(),
                    },
                    ensure_ascii=True,
                    separators=(",", ":"),
                ),
            )
        for diagnostic in (*execution.provider_warnings, *external_diagnostics):
            LOGGER.warning("External lookup diagnostic: %s", diagnostic)

    def _append_availability_warnings(
        self,
        result: dict[str, Any],
        artifacts: Mapping[str, Any],
        *,
        variant_type: str,
        is_exon_cnv: bool,
        clinvar: Mapping[str, Any],
        clingen: Mapping[str, Any],
    ) -> None:
        warnings = result["warnings"]
        if variant_type.lower() in {"5utr", "3utr"}:
            warnings.append(
                "Automatic UTR evaluation is limited to ENIGMA Appendix G "
                "population criteria and exact variant-specific curated evidence. "
                "No pathogenic or benign effect is inferred from UTR location alone, "
                "and Figure 1A SpliceAI/BayesDel criteria are not applicable."
            )
        if is_exon_cnv:
            warnings.append(
                "Small-variant coordinate-dependent evidence was not evaluated because "
                "this exon-level copy-number variant has uncertain genomic breakpoints. "
                "Population evidence was evaluated through the general ENIGMA Appendix G "
                "exon-CNV decision path."
            )
            exon_cnv = artifacts.get("exon_cnv_result") or {}
            if exon_cnv.get("reason"):
                warnings.append(exon_cnv["reason"])
            table9 = artifacts.get("table9_result") or {}
            if not table9.get("applies"):
                warnings.append(
                    "PS3/BS3 was not applied because this variant has no applicable "
                    "variant-specific recommendation in ENIGMA Table 9."
                )
        elif not artifacts.get("grch37") and not artifacts.get("grch38"):
            warnings.append(
                "Coordinate-dependent evidence was not evaluated because genomic "
                "coordinates could not be resolved."
            )
        for warning in self.health.user_warnings() if self.health is not None else ():
            if warning not in warnings:
                warnings.append(warning)
        result["warnings"] = refreshed_external_warnings(
            warnings,
            clinvar=clinvar,
            clingen=clingen,
        )
