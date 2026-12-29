"""Configurable technical evidence checks (not clinical thresholds)."""

from .models import QualityConfig, TrioCall


def assess_quality(trio: TrioCall, config: QualityConfig) -> tuple[str, list[str]]:
    reasons: list[str] = []
    if config.require_pass and trio.variant.filter not in {None, ".", "PASS"}:
        reasons.append("filtered_variant")
    for role, call in (("father", trio.father), ("mother", trio.mother), ("proband", trio.proband)):
        if call.genotype_state in {"missing_record", "no_call", "partially_called"}:
            reasons.append(f"{role}_{call.genotype_state}")
            continue
        if call.dp is None:
            reasons.append(f"missing_{role}_dp")
        elif call.dp < config.min_dp:
            reasons.append(f"low_{role}_dp")
        if call.gq is None:
            reasons.append(f"missing_{role}_gq")
        elif call.gq < config.min_gq:
            reasons.append(f"low_{role}_gq")
        if call.genotype_state in {"heterozygous", "hom_alt", "hemizygous_alt"}:
            if call.alt_depth is None:
                reasons.append(f"missing_{role}_ad")
            elif call.alt_depth < config.min_alt_depth:
                reasons.append(f"low_{role}_alt_depth")
        if (
            call.genotype_state == "heterozygous"
            and call.allele_balance is not None
            and not config.het_ab_min <= call.allele_balance <= config.het_ab_max
        ):
            reasons.append(f"{role}_allele_balance_out_of_range")
    uncertain = any("missing" in r or "no_call" in r or "partially" in r for r in reasons)
    if not reasons:
        return "quality_pass", []
    return ("quality_uncertain" if uncertain else "quality_fail"), reasons
