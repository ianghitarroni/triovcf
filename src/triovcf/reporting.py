"""Reproducible CSV/JSON/editorial HTML and ZIP exports."""

from __future__ import annotations

import csv
import base64
import gzip
import hashlib
import json
import platform
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

from jinja2 import Environment, FileSystemLoader, select_autoescape

from .models import AnalysisConfig, AnalysisResult
from .version import __version__

LABELS = {
    "de_novo_candidate": "De novo",
    "autosomal_recessive_homozygous": "Recesiva",
    "maternal_inherited": "Materna",
    "paternal_inherited": "Paterna",
    "biparental_or_ambiguous": "Biparental",
    "x_linked_maternal": "Ligada al X",
    "x_linked_de_novo_candidate": "De novo X",
    "mendelian_inconsistency": "Inconsistencia",
    "low_quality_evidence": "Baja calidad",
    "insufficient_evidence": "Insuficiente",
    "non_informative": "No informativa",
}


def _checksum(path: Path | None) -> str | None:
    if not path or not path.exists():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _bar_items(
    counts: Counter[str], labels: dict[str, str] | None = None
) -> list[dict[str, object]]:
    maximum = max(counts.values(), default=1)
    return [
        {
            "key": key,
            "label": (labels or {}).get(key, key),
            "value": value,
            "percent": round(value / maximum * 100, 1),
        }
        for key, value in counts.most_common()
    ]


def _histogram(values: list[float], bins: int = 12) -> list[dict[str, float | int | str]]:
    if not values:
        return []
    low, high = min(values), max(values)
    width = (high - low) / bins or 1
    counts = [0] * bins
    for value in values:
        counts[min(int((value - low) / width), bins - 1)] += 1
    maximum = max(counts) or 1
    return [
        {
            "label": f"{low + index * width:.0f}",
            "value": count,
            "height": round(count / maximum * 100, 1),
        }
        for index, count in enumerate(counts)
    ]


def _report_context(result: AnalysisResult, config: AnalysisConfig) -> dict[str, object]:
    inheritance = Counter(f.inheritance.code for f in result.findings)
    chromosomes = Counter(f.trio.variant.chrom for f in result.findings)
    quality = Counter(f.trio.quality_status for f in result.findings)
    dp = [float(f.trio.proband.dp) for f in result.findings if f.trio.proband.dp is not None]
    gq = [float(f.trio.proband.gq) for f in result.findings if f.trio.proband.gq is not None]
    ab = [
        float(f.trio.proband.allele_balance) * 100
        for f in result.findings
        if f.trio.proband.allele_balance is not None
    ]
    return {
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        "version": __version__,
        "config": config,
        "result": result,
        "findings": result.findings,
        "inheritance_bars": _bar_items(inheritance, LABELS),
        "chromosome_bars": _bar_items(chromosomes),
        "quality_bars": _bar_items(quality),
        "dp_hist": _histogram(dp),
        "gq_hist": _histogram(gq),
        "ab_hist": _histogram(ab),
        "median_dp": round(sorted(dp)[len(dp) // 2], 1) if dp else None,
        "median_gq": round(sorted(gq)[len(gq) // 2], 1) if gq else None,
        "quality_rate": round(
            100 * quality.get("quality_pass", 0) / max(len(result.findings), 1), 1
        ),
        "candidate_count": sum(
            value
            for key, value in inheritance.items()
            if key not in {"non_informative", "low_quality_evidence", "insufficient_evidence"}
        ),
        "annotated_count": sum(
            bool(finding.annotation.gene_symbol or finding.annotation.gene_id)
            for finding in result.findings
        ),
    }


def _csv_rows(result: AnalysisResult) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    for finding in result.findings:
        trio = finding.trio
        rows.append(
            {
                "variant_id": trio.variant.key,
                "gene": finding.annotation.gene_symbol or trio.variant.gene or "",
                "consequence": "&".join(finding.annotation.consequence_terms),
                "most_severe_consequence": finding.annotation.most_severe_consequence or "",
                "variant_impact": finding.annotation.impact or "",
                "gene_description": finding.annotation.gene_description or "",
                "transcript_id": finding.annotation.transcript_id or "",
                "hgvsc": finding.annotation.hgvsc or "",
                "hgvsp": finding.annotation.hgvsp or "",
                "population_af": finding.annotation.population_af,
                "chrom": trio.variant.chrom,
                "position": trio.variant.pos,
                "ref": trio.variant.ref,
                "alt": trio.variant.alt,
                "variant_type": (
                    "SNV" if len(trio.variant.ref) == 1 and len(trio.variant.alt) == 1 else "INDEL"
                ),
                "inheritance_code": finding.inheritance.code,
                "inheritance_label": finding.inheritance.label,
                "confidence": finding.inheritance.confidence,
                "clinvar_significance": finding.annotation.clinvar.get("CLNSIG", ""),
                "proband_gt": trio.proband.gt,
                "father_gt": trio.father.gt,
                "mother_gt": trio.mother.gt,
                "proband_state": trio.proband.genotype_state,
                "father_state": trio.father.genotype_state,
                "mother_state": trio.mother.genotype_state,
                "proband_dp": trio.proband.dp,
                "father_dp": trio.father.dp,
                "mother_dp": trio.mother.dp,
                "proband_gq": trio.proband.gq,
                "father_gq": trio.father.gq,
                "mother_gq": trio.mother.gq,
                "proband_ab": trio.proband.allele_balance,
                "quality_status": trio.quality_status,
            }
        )
    return rows


def export_result(result: AnalysisResult, config: AnalysisConfig) -> dict[str, Path]:
    out = config.output_dir
    out.mkdir(parents=True, exist_ok=True)
    # Versions anteriores emitted a second HTML report. Remove only that known
    # legacy artifact so a reused output directory still has one canonical report.
    (out / "variant_explorer.html").unlink(missing_ok=True)
    rows = _csv_rows(result)
    names = ["all_variants.csv", "candidate_variants.csv"]
    for name in names:
        selected = (
            rows
            if name.startswith("all")
            else [
                row
                for row in rows
                if row["inheritance_code"]
                not in {"non_informative", "low_quality_evidence", "insufficient_evidence"}
            ]
        )
        with (out / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]) if rows else ["variant_id"])
            writer.writeheader()
            writer.writerows(selected)
    with (out / "compound_heterozygous_candidates.csv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        fields = ["gene", "maternal_variant", "paternal_variant", "classification"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(result.compound_het_candidates)
    (out / "quality_control.json").write_text(
        json.dumps(result.summary, indent=2), encoding="utf-8"
    )
    (out / "analysis_config.json").write_text(
        json.dumps(config.public_dict(), indent=2, default=str), encoding="utf-8"
    )
    manifest = {
        "program_version": __version__,
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "assembly": config.assembly,
        "scope": config.analysis_scope,
        "python": platform.python_version(),
        "inputs": {"vcf": config.vcf.name if config.vcf else None, "sha256": _checksum(config.vcf)},
        "parameters": config.public_dict(),
        "counts": result.summary,
        "warnings": result.warnings,
    }
    (out / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, default=str), encoding="utf-8"
    )
    (out / "warnings.txt").write_text("\n".join(result.warnings), encoding="utf-8")
    (out / "analysis.log").write_text("Analysis completed\n", encoding="utf-8")
    environment = Environment(
        loader=FileSystemLoader(Path(__file__).with_name("templates")),
        autoescape=select_autoescape(["html"]),
    )
    rows_json = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode("utf-8")
    rows_gzip_b64 = base64.b64encode(gzip.compress(rows_json, compresslevel=9)).decode("ascii")
    explorer_html = environment.get_template("variant_explorer.html").render(
        row_count=len(rows),
        rows_gzip_b64=rows_gzip_b64,
        generated_at=datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC"),
        config=config,
        version=__version__,
    )
    html = environment.get_template("report.html").render(
        **_report_context(result, config), explorer_html=explorer_html
    )
    (out / "summary.html").write_text(html, encoding="utf-8")
    files = {
        name: out / name
        for name in [
            *names,
            "compound_heterozygous_candidates.csv",
            "quality_control.json",
            "analysis_config.json",
            "run_manifest.json",
            "warnings.txt",
            "analysis.log",
            "summary.html",
        ]
    }
    archive = out / "trio-vcf-results.zip"
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as bundle:
        for path in files.values():
            bundle.write(path, path.name)
    files[archive.name] = archive
    return files
