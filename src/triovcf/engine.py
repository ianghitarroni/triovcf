"""Application orchestration; adapters call only run_analysis."""

from collections import Counter

from .annotations import ClinVarAnnotator, EnsemblVEPClient
from .inheritance import classify_inheritance, find_compound_hets
from .models import AnalysisConfig, AnalysisResult, VariantFinding
from .quality import assess_quality
from .reporting import export_result
from .vcf import stream_trios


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
        annotations = EnsemblVEPClient(config.assembly, config.output_dir / ".cache").annotate(
            [f.trio.variant for f in findings]
        )
        for finding in findings:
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
