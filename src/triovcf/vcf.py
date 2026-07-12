"""Streaming VCF readers; cyvcf2 is preferred when installed, text fallback supports demos."""

from __future__ import annotations

import gzip
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, TextIO

from .errors import InputValidationError, SampleMappingError
from .genotypes import make_call
from .models import AnalysisConfig, TrioCall, VariantRecord


@contextmanager
def _open(path: Path) -> Iterator[TextIO]:
    handle = gzip.open(path, "rt") if path.suffix == ".gz" else path.open(encoding="utf-8")
    try:
        yield handle
    finally:
        handle.close()


def read_bed(path: Path | None) -> dict[str, list[tuple[int, int]]]:
    regions: dict[str, list[tuple[int, int]]] = {}
    if not path:
        return regions
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            chrom, start, end, *_ = line.rstrip().split("\t")
            regions.setdefault(chrom.removeprefix("chr"), []).append((int(start) + 1, int(end)))
    return regions


def list_vcf_samples(path: Path) -> list[str]:
    """Return sample IDs from a VCF header without reading variant records."""
    if not path.exists():
        raise InputValidationError("El archivo VCF no existe.")
    with _open(path) as handle:
        for line in handle:
            if line.startswith("#CHROM"):
                return line.rstrip().split("\t")[9:]
    raise InputValidationError("No se encontro una cabecera VCF #CHROM.")


def _inside(chrom: str, pos: int, regions: dict[str, list[tuple[int, int]]]) -> bool:
    return not regions or any(
        start <= pos <= end for start, end in regions.get(chrom.removeprefix("chr"), [])
    )


def _value(data: dict[str, str], key: str) -> int | float | None:
    value = data.get(key, ".")
    if value in {"", "."}:
        return None
    try:
        return float(value) if key == "GQ" else int(value)
    except ValueError:
        return None


def _sample(sample_id: str, fmt: list[str], value: str):
    data = dict(zip(fmt, value.split(":"), strict=False))
    ad_values = data.get("AD", ".").split(",")
    ad = None
    if len(ad_values) >= 2 and all(x.isdigit() for x in ad_values[:2]):
        ad = (int(ad_values[0]), int(ad_values[1]))
    dp_value, gq_value = _value(data, "DP"), _value(data, "GQ")
    return make_call(
        sample_id,
        data.get("GT"),
        int(dp_value) if dp_value is not None else None,
        float(gq_value) if gq_value is not None else None,
        ad,
    )


def stream_multisample(config: AnalysisConfig) -> Iterator[TrioCall]:
    if not config.vcf or not config.vcf.exists():
        raise InputValidationError("El VCF multimuesta no existe.")
    regions = read_bed(config.bed)
    with _open(config.vcf) as handle:
        samples: list[str] = []
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                samples = line.rstrip().split("\t")[9:]
                missing = {config.father_id, config.mother_id, config.proband_id} - set(samples)
                if missing:
                    raise SampleMappingError(
                        f"Muestras no encontradas: {', '.join(sorted(missing))}"
                    )
                continue
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            chrom, pos, vid, ref, alts, qual, filt, info, fmt = fields[:9]
            if not _inside(chrom, int(pos), regions):
                continue
            alt_list = alts.split(",")
            sample_values = dict(zip(samples, fields[9:], strict=False))
            for alt in alt_list:
                parsed_info = {
                    item.split("=", 1)[0]: item.split("=", 1)[1] if "=" in item else True
                    for item in info.split(";")
                }
                variant = VariantRecord(
                    config.assembly,
                    chrom.removeprefix("chr"),
                    int(pos),
                    ref,
                    alt,
                    original_chrom=chrom,
                    variant_id=None if vid == "." else vid,
                    qual=None if qual == "." else float(qual),
                    filter=filt,
                    info=parsed_info,
                    gene=str(parsed_info.get("GENE")) if "GENE" in parsed_info else None,
                )
                yield TrioCall(
                    variant,
                    _sample(config.father_id, fmt.split(":"), sample_values[config.father_id]),
                    _sample(config.mother_id, fmt.split(":"), sample_values[config.mother_id]),
                    _sample(config.proband_id, fmt.split(":"), sample_values[config.proband_id]),
                )


def stream_trios(config: AnalysisConfig) -> Iterator[TrioCall]:
    if config.input_mode == "multisample":
        yield from stream_multisample(config)
        return
    raise InputValidationError(
        "El modo de tres VCF requiere archivos bgzip indexados y cyvcf2; use un VCF multimuesta en este MVP."
    )
