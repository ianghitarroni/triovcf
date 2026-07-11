"""Genotype normalization helpers."""

from __future__ import annotations

from .models import GenotypeState, SampleCall


def genotype_state(gt: str | None) -> GenotypeState:
    if gt is None or gt in {".", "./.", ".|."}:
        return "no_call"
    alleles = gt.replace("|", "/").split("/")
    if any(a == "." for a in alleles):
        return "partially_called"
    try:
        values = [int(a) for a in alleles]
    except ValueError:
        return "unsupported"
    if any(a > 1 for a in values):
        return "unsupported"
    if len(values) == 1:
        return "hemizygous_ref" if values[0] == 0 else "hemizygous_alt"
    if len(values) != 2:
        return "unsupported"
    if values == [0, 0]:
        return "hom_ref"
    if values == [1, 1]:
        return "hom_alt"
    if sorted(values) == [0, 1]:
        return "heterozygous"
    return "unsupported"


def make_call(
    sample_id: str,
    gt: str | None,
    dp: int | None = None,
    gq: float | None = None,
    ad: tuple[int, int] | None = None,
    *,
    explicit_record: bool = True,
) -> SampleCall:
    ref_depth, alt_depth = ad if ad else (None, None)
    total = (ref_depth or 0) + (alt_depth or 0)
    ab = alt_depth / total if alt_depth is not None and total else None
    state: GenotypeState = genotype_state(gt) if explicit_record else "missing_record"
    return SampleCall(
        sample_id=sample_id,
        gt=gt,
        genotype_state=state,
        dp=dp,
        gq=gq,
        ref_depth=ref_depth,
        alt_depth=alt_depth,
        allele_balance=ab,
        phased=bool(gt and "|" in gt),
        explicit_record=explicit_record,
        evidence_status="usable" if explicit_record else "missing",
    )
