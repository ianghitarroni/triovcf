"""Reproducible CSV/JSON/HTML and ZIP exports."""

from __future__ import annotations

import csv
import hashlib
import json
import platform
import zipfile
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path

from jinja2 import Template

from .version import __version__
from .models import AnalysisConfig, AnalysisResult

HTML = """<!doctype html><html lang=\"es\"><meta charset=\"utf-8\"><title>Trio VCF Explorer</title>
<style>body{font:16px Georgia,serif;color:#173b3f;background:#f6f2e8;max-width:1100px;margin:40px auto;padding:0 24px}h1,h2{font-family:Georgia,serif}table{width:100%;border-collapse:collapse;background:#fff}th,td{padding:9px;border-bottom:1px solid #d8d2c4;text-align:left;font:13px ui-monospace,monospace}.notice{border-left:4px solid #b27622;padding:12px 16px;background:#fff8e8}</style>
<h1>Trio VCF Explorer</h1><p class=\"notice\"><b>Uso educativo y de investigación.</b> Este informe no es diagnóstico ni confirma patogenicidad.</p>
<h2>Resumen</h2><ul>{% for key,value in summary.items() %}<li>{{key}}: {{value}}</li>{% endfor %}</ul>
<h2>Advertencias</h2><ul>{% for warning in warnings %}<li>{{warning}}</li>{% endfor %}</ul>
<h2>Variantes</h2><table><tr><th>Variante</th><th>Gen</th><th>Clasificación</th><th>Confianza</th></tr>{% for f in findings %}<tr><td>{{f.trio.variant.key}}</td><td>{{f.annotation.gene_symbol or f.trio.variant.gene or ''}}</td><td>{{f.inheritance.label}}</td><td>{{f.inheritance.confidence}}</td></tr>{% endfor %}</table>
<h2>Limitaciones</h2><p>Solo variantes germinales pequeñas presentes en los archivos. No realiza calling, ACMG, CNV/SV, mosaicismo ni diagnóstico.</p></html>"""


def _checksum(path: Path | None) -> str | None:
    if not path or not path.exists():
        return None
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def export_result(result: AnalysisResult, config: AnalysisConfig) -> dict[str, Path]:
    out = config.output_dir
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for finding in result.findings:
        trio = finding.trio
        rows.append(
            {
                "variant_id": trio.variant.key,
                "gene": finding.annotation.gene_symbol or trio.variant.gene or "",
                "consequence": "&".join(finding.annotation.consequence_terms),
                "inheritance_code": finding.inheritance.code,
                "inheritance_label": finding.inheritance.label,
                "confidence": finding.inheritance.confidence,
                "clinvar_significance": finding.annotation.clinvar.get("CLNSIG", ""),
                "proband_gt": trio.proband.gt,
                "father_gt": trio.father.gt,
                "mother_gt": trio.mother.gt,
                "quality_status": trio.quality_status,
            }
        )
    names = ["all_variants.csv", "candidate_variants.csv"]
    for name in names:
        selected = (
            rows
            if name.startswith("all")
            else [
                r
                for r in rows
                if r["inheritance_code"]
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
    (out / "summary.html").write_text(
        Template(HTML).render(
            result=asdict(result),
            summary=result.summary,
            warnings=result.warnings,
            findings=result.findings,
        ),
        encoding="utf-8",
    )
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
