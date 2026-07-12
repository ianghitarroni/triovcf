"""Typed domain models shared by every adapter."""

from __future__ import annotations

from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Literal

GenotypeState = Literal[
    "hom_ref",
    "heterozygous",
    "hom_alt",
    "hemizygous_ref",
    "hemizygous_alt",
    "no_call",
    "partially_called",
    "low_quality",
    "missing_record",
    "unsupported",
]


@dataclass(slots=True)
class QualityConfig:
    min_dp: int = 10
    min_gq: float = 20
    min_alt_depth: int = 3
    het_ab_min: float = 0.20
    het_ab_max: float = 0.80
    require_pass: bool = True


@dataclass(slots=True)
class SampleCall:
    sample_id: str
    gt: str | None
    genotype_state: GenotypeState
    dp: int | None = None
    gq: float | None = None
    ref_depth: int | None = None
    alt_depth: int | None = None
    allele_balance: float | None = None
    phased: bool = False
    evidence_status: str = "usable"
    warnings: list[str] = field(default_factory=list)
    pl: list[int] | None = None
    ps: int | None = None
    explicit_record: bool = True


@dataclass(slots=True)
class VariantRecord:
    assembly: str
    chrom: str
    pos: int
    ref: str
    alt: str
    original_chrom: str | None = None
    variant_id: str | None = None
    qual: float | None = None
    filter: str | None = None
    info: dict[str, Any] = field(default_factory=dict)
    gene: str | None = None

    @property
    def key(self) -> str:
        chrom = self.chrom.removeprefix("chr")
        return f"{self.assembly}:{chrom}:{self.pos}:{self.ref}:{self.alt}"


@dataclass(slots=True)
class TrioCall:
    variant: VariantRecord
    father: SampleCall
    mother: SampleCall
    proband: SampleCall
    quality_status: str = "quality_uncertain"
    quality_reasons: list[str] = field(default_factory=list)


@dataclass(slots=True)
class InheritanceResult:
    code: str
    label: str
    confidence: Literal["high", "medium", "low", "insufficient"]
    evidence: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    explanation: str = ""


@dataclass(slots=True)
class VariantAnnotation:
    gene_id: str | None = None
    gene_symbol: str | None = None
    transcript_id: str | None = None
    consequence_terms: list[str] = field(default_factory=list)
    impact: str | None = None
    hgvsc: str | None = None
    hgvsp: str | None = None
    gene_description: str | None = None
    biotype: str | None = None
    canonical: bool = False
    mane_select: str | None = None
    exon: str | None = None
    intron: str | None = None
    protein_id: str | None = None
    amino_acids: str | None = None
    codons: str | None = None
    variant_class: str | None = None
    most_severe_consequence: str | None = None
    sift_prediction: str | None = None
    polyphen_prediction: str | None = None
    population_af: float | None = None
    clinvar: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)


@dataclass(slots=True)
class AnalysisConfig:
    input_mode: Literal["multisample", "individual"] = "multisample"
    vcf: Path | None = None
    father_vcf: Path | None = None
    mother_vcf: Path | None = None
    proband_vcf: Path | None = None
    father_id: str = "FATHER"
    mother_id: str = "MOTHER"
    proband_id: str = "CHILD"
    proband_sex: Literal["male", "female", "unknown"] = "unknown"
    analysis_scope: Literal["exome", "genome"] = "exome"
    assembly: Literal["GRCh37", "GRCh38"] = "GRCh38"
    bed: Path | None = None
    normalization_mode: Literal["validate", "bcftools", "skip"] = "validate"
    reference_fasta: Path | None = None
    annotate_vep: bool = True
    vep_max_variants: int = 500
    vep_batch_size: int = 100
    clinvar_mode: Literal["none", "local", "download_and_cache"] = "none"
    clinvar_vcf: Path | None = None
    output_dir: Path = Path("results")
    quality: QualityConfig = field(default_factory=QualityConfig)

    def public_dict(self) -> dict[str, Any]:
        data = asdict(self)
        for key, value in list(data.items()):
            if isinstance(value, Path):
                data[key] = value.name
        return data


@dataclass(slots=True)
class VariantFinding:
    trio: TrioCall
    inheritance: InheritanceResult
    annotation: VariantAnnotation = field(default_factory=VariantAnnotation)


@dataclass(slots=True)
class AnalysisResult:
    findings: list[VariantFinding]
    compound_het_candidates: list[dict[str, Any]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    summary: dict[str, int] = field(default_factory=dict)
    output_files: dict[str, Path] = field(default_factory=dict)
