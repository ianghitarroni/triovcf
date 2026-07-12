"""Application orchestration; adapters call only run_analysis."""

from collections import Counter

from .annotations import ClinVarAnnotator, EnsemblVEPClient
from .inheritance import classify_inheritance, find_compound_hets
from .models import AnalysisConfig, AnalysisResult, VariantFinding
from .quality import assess_quality
from .reporting import export_result
from .vcf import stream_trios

ANNOTATION_PRIORITY = {
    "de_novo_candidate": 0,
    "x_linked_de_novo_candidate": 1,
    "autosomal_recessive_homozygous": 2,
    "mendelian_inconsistency": 3,
    "x_linked_maternal": 4,
    "maternal_inherited": 5,
    "paternal_inherited": 5,
    "biparental_or_ambiguous": 6,
}


def run_analysis(config: AnalysisConfig) -> AnalysisResult:
    warnings: list[str] = []
    if config.analysis_scope == "exome" and config.bed is None:
        warnings.append(
            "No se proporcionó BED: se procesaron las variantes presentes; no se afirma cobertura completa del exoma."
        )
    if config.normalization_mode == "skip":
        warnings.append("Se omitió la validación de normalización por decisión del usuario.")
    findings: list[VariantFinding] = []
    for trio in stream_trios(config):
        trio.quality_status, trio.quality_reasons = assess_quality(trio, config.quality)
        inheritance = classify_inheritance(trio, config.proband_sex)
        findings.append(VariantFinding(trio, inheritance))
    if config.annotate_vep and findings:
        annotatable = [
            finding
            for finding in findings
            if finding.inheritance.code
            not in {"non_informative", "low_quality_evidence", "insufficient_evidence"}
        ]
        annotatable.sort(
            key=lambda finding: (
                ANNOTATION_PRIORITY.get(finding.inheritance.code, 99),
                finding.trio.variant.chrom,
                finding.trio.variant.pos,
            )
        )
        selected = annotatable[: config.vep_max_variants]
        if len(annotatable) > len(selected):
            warnings.append(
                f"VEP se limito a {len(selected)} de {len(annotatable)} candidatos tecnicos; "
                "ajuste vep_max_variants para ampliar la anotacion."
            )
        annotations = EnsemblVEPClient(
            config.assembly,
            config.output_dir / ".cache",
            batch_size=config.vep_batch_size,
        ).annotate([finding.trio.variant for finding in selected])
        for finding in selected:
            finding.annotation = annotations.get(finding.trio.variant.key, finding.annotation)
    if config.clinvar_mode == "local":
        annotator = ClinVarAnnotator(config.clinvar_vcf)
        for finding in findings:
            finding.annotation.clinvar = annotator.annotate(finding.trio.variant)
    pairs = find_compound_hets(findings)
    counts = Counter(f.inheritance.code for f in findings)
    summary = {
        "total_variants": len(findings),
        "quality_pass": sum(f.trio.quality_status == "quality_pass" for f in findings),
        **dict(counts),
        "compound_het_pairs": len(pairs),
    }
    result = AnalysisResult(findings, pairs, warnings, summary)
    result.output_files = export_result(result, config)
    return result
