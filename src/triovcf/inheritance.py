"""Pure, conservative inheritance classification rules."""

from __future__ import annotations

from collections import defaultdict
from typing import Literal

from .models import InheritanceResult, TrioCall, VariantFinding

PAR = {
    "GRCh37": ((60001, 2699520), (154931044, 155260560)),
    "GRCh38": ((10001, 2781479), (155701383, 156030895)),
}
ALT = {"heterozygous", "hom_alt", "hemizygous_alt"}
UNUSABLE = {"missing_record", "no_call", "partially_called", "low_quality", "unsupported"}


def is_x(chrom: str) -> bool:
    return chrom.removeprefix("chr").upper() == "X"


def in_par(assembly: str, pos: int) -> bool:
    return any(start <= pos <= end for start, end in PAR[assembly])


def _result(
    code: str,
    label: str,
    confidence: Literal["high", "medium", "low", "insufficient"],
    evidence: list[str],
    warning: str = "",
) -> InheritanceResult:
    return InheritanceResult(
        code=code,
        label=label,
        confidence=confidence,
        evidence=evidence,
        warnings=[warning] if warning else [],
        explanation=f"Clasificación técnica compatible con {label.lower()}; no constituye un diagnóstico.",
    )


def classify_inheritance(trio: TrioCall, proband_sex: str = "unknown") -> InheritanceResult:
    f, m, p = trio.father.genotype_state, trio.mother.genotype_state, trio.proband.genotype_state
    if p in UNUSABLE:
        return _result(
            "insufficient_evidence", "Evidencia insuficiente", "insufficient", [f"proband={p}"]
        )
    if f in UNUSABLE or m in UNUSABLE:
        return _result(
            "insufficient_evidence",
            "Evidencia insuficiente",
            "insufficient",
            [f"father={f}", f"mother={m}"],
            "No se infiere 0/0 a partir de una posición ausente.",
        )
    if trio.quality_status != "quality_pass":
        return _result(
            "low_quality_evidence", "Evidencia de baja calidad", "low", trio.quality_reasons
        )

    if is_x(trio.variant.chrom) and not in_par(trio.variant.assembly, trio.variant.pos):
        if proband_sex == "unknown":
            return _result(
                "insufficient_evidence",
                "Evidencia insuficiente",
                "insufficient",
                ["proband_sex=unknown"],
            )
        if proband_sex == "male" and p in ALT:
            if m in ALT:
                return _result(
                    "x_linked_maternal",
                    "Transmisión materna ligada al X",
                    "high",
                    [f"mother={m}", f"proband={p}"],
                )
            if m == "hom_ref":
                return _result(
                    "x_linked_de_novo_candidate",
                    "Posible variante de novo ligada al X",
                    "high",
                    ["mother=hom_ref", f"proband={p}"],
                )

    if p == "hom_alt" and f == "heterozygous" and m == "heterozygous":
        return _result(
            "autosomal_recessive_homozygous",
            "Compatible con herencia autosómica recesiva",
            "high",
            ["father=het", "mother=het", "proband=hom_alt"],
        )
    if p in ALT and f == "hom_ref" and m == "hom_ref":
        return _result(
            "de_novo_candidate",
            "Posible variante de novo",
            "high",
            ["father=hom_ref", "mother=hom_ref", f"proband={p}"],
        )
    if p in ALT and m in ALT and f == "hom_ref":
        return _result(
            "maternal_inherited",
            "Variante heredada de la madre",
            "high",
            [f"mother={m}", f"proband={p}"],
        )
    if p in ALT and f in ALT and m == "hom_ref":
        return _result(
            "paternal_inherited",
            "Variante heredada del padre",
            "high",
            [f"father={f}", f"proband={p}"],
        )
    if p in ALT and f in ALT and m in ALT:
        return _result(
            "biparental_or_ambiguous",
            "Herencia biparental o ambigua",
            "medium",
            [f"father={f}", f"mother={m}", f"proband={p}"],
        )
    if p == "hom_ref" and f == "hom_alt" and m == "hom_alt":
        return _result(
            "mendelian_inconsistency",
            "Inconsistencia mendeliana",
            "high",
            ["parents=hom_alt", "proband=hom_ref"],
        )
    return _result(
        "non_informative",
        "Variante no informativa",
        "medium",
        [f"father={f}", f"mother={m}", f"proband={p}"],
    )


def find_compound_hets(findings: list[VariantFinding]) -> list[dict[str, str]]:
    by_gene: dict[str, dict[str, list[VariantFinding]]] = defaultdict(lambda: defaultdict(list))
    for item in findings:
        gene = item.annotation.gene_symbol or item.trio.variant.gene
        if (
            gene
            and item.trio.proband.genotype_state == "heterozygous"
            and item.trio.quality_status == "quality_pass"
        ):
            if item.inheritance.code in {"maternal_inherited", "paternal_inherited"}:
                by_gene[gene][item.inheritance.code].append(item)
    pairs: list[dict[str, str]] = []
    for gene, origin in by_gene.items():
        for maternal in origin["maternal_inherited"]:
            for paternal in origin["paternal_inherited"]:
                pairs.append(
                    {
                        "gene": gene,
                        "maternal_variant": maternal.trio.variant.key,
                        "paternal_variant": paternal.trio.variant.key,
                        "classification": "compound_het_in_trans_inferred",
                    }
                )
    return pairs
