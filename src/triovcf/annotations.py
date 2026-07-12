"""Optional, isolated and failure-tolerant functional annotation clients."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import requests

from .models import VariantAnnotation, VariantRecord

IMPACT_ORDER = {"HIGH": 0, "MODERATE": 1, "LOW": 2, "MODIFIER": 3}


class EnsemblVEPClient:
    """Annotate variants and affected genes through Ensembl REST.

    No sample identifiers or VCF files are transmitted. Only coordinates, alleles and assembly
    are sent. Responses are cached as JSON and partial failures do not stop the analysis.
    """

    def __init__(
        self,
        assembly: str,
        cache_dir: Path,
        timeout: float = 30,
        retries: int = 2,
        batch_size: int = 100,
    ) -> None:
        self.assembly = assembly
        self.cache_dir = cache_dir
        self.timeout = timeout
        self.retries = retries
        self.batch_size = max(1, min(batch_size, 200))
        self.server = (
            "https://grch37.rest.ensembl.org"
            if assembly == "GRCh37"
            else "https://rest.ensembl.org"
        )
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def _best_transcript(item: dict[str, Any]) -> dict[str, Any]:
        transcripts = item.get("transcript_consequences") or []
        if not transcripts:
            return {}
        return min(
            transcripts,
            key=lambda tc: (
                not bool(tc.get("mane_select")),
                not bool(tc.get("canonical")),
                IMPACT_ORDER.get(str(tc.get("impact")), 9),
                str(tc.get("transcript_id", "")),
            ),
        )

    @staticmethod
    def _population_af(item: dict[str, Any], alt_allele: str) -> float | None:
        frequencies: list[float] = []
        for colocated in item.get("colocated_variants") or []:
            allele_frequencies = colocated.get("frequencies") or {}
            populations = allele_frequencies.get(alt_allele) or {}
            for population, value in populations.items():
                if "gnomad" in population.lower() and isinstance(value, (int, float)):
                    frequencies.append(float(value))
        return max(frequencies, default=None)

    def _request(
        self, path: str, payload: dict[str, Any], params: dict[str, Any] | None = None
    ) -> Any:
        for attempt in range(self.retries + 1):
            try:
                response = requests.post(
                    f"{self.server}{path}",
                    json=payload,
                    params=params,
                    headers={"Content-Type": "application/json", "Accept": "application/json"},
                    timeout=self.timeout,
                )
                if response.status_code == 429:
                    retry_after = float(response.headers.get("Retry-After", 2**attempt))
                    time.sleep(min(retry_after, 30))
                    continue
                response.raise_for_status()
                return response.json()
            except (requests.RequestException, ValueError):
                if attempt == self.retries:
                    return None
                time.sleep(2**attempt)
        return None

    def _gene_descriptions(self, gene_ids: set[str]) -> dict[str, str]:
        descriptions: dict[str, str] = {}
        ordered = sorted(gene_ids)
        for start in range(0, len(ordered), 500):
            data = self._request("/lookup/id", {"ids": ordered[start : start + 500]})
            if not isinstance(data, dict):
                continue
            for gene_id, record in data.items():
                if isinstance(record, dict) and record.get("description"):
                    descriptions[gene_id] = str(record["description"]).split(" [Source:", 1)[0]
        return descriptions

    def annotate(self, variants: list[VariantRecord]) -> dict[str, VariantAnnotation]:
        raw: list[tuple[VariantRecord, dict[str, Any]]] = []
        failed: list[VariantRecord] = []
        params: dict[str, Any] = {
            "canonical": 1,
            "hgvs": 1,
            "numbers": 1,
            "protein": 1,
            "pick": 0,
        }
        if self.assembly == "GRCh38":
            params["mane"] = 1
        for start in range(0, len(variants), self.batch_size):
            batch = variants[start : start + self.batch_size]
            payload = {"variants": [f"{v.chrom} {v.pos} . {v.ref} {v.alt} . . ." for v in batch]}
            data = self._request("/vep/human/region", payload, params)
            if not isinstance(data, list):
                failed.extend(batch)
                continue
            for variant, item in zip(batch, data, strict=False):
                raw.append((variant, item))
            if len(data) < len(batch):
                failed.extend(batch[len(data) :])

        gene_ids = {
            str(tc["gene_id"])
            for _, item in raw
            if (tc := self._best_transcript(item)).get("gene_id")
        }
        descriptions = self._gene_descriptions(gene_ids)
        result: dict[str, VariantAnnotation] = {}
        for variant, item in raw:
            tc = self._best_transcript(item)
            gene_id = tc.get("gene_id")
            result[variant.key] = VariantAnnotation(
                gene_id=gene_id,
                gene_symbol=tc.get("gene_symbol"),
                transcript_id=tc.get("transcript_id"),
                consequence_terms=tc.get("consequence_terms", []),
                impact=tc.get("impact"),
                hgvsc=tc.get("hgvsc"),
                hgvsp=tc.get("hgvsp"),
                gene_description=descriptions.get(str(gene_id)),
                biotype=tc.get("biotype"),
                canonical=bool(tc.get("canonical")),
                mane_select=tc.get("mane_select"),
                exon=tc.get("exon"),
                intron=tc.get("intron"),
                protein_id=tc.get("protein_id"),
                amino_acids=tc.get("amino_acids"),
                codons=tc.get("codons"),
                variant_class=item.get("variant_class"),
                most_severe_consequence=item.get("most_severe_consequence"),
                sift_prediction=tc.get("sift_prediction"),
                polyphen_prediction=tc.get("polyphen_prediction"),
                population_af=self._population_af(
                    item, str(tc.get("variant_allele") or variant.alt)
                ),
            )
        for variant in failed:
            result[variant.key] = VariantAnnotation(
                warnings=["Ensembl VEP no disponible; la variante continua sin anotacion."]
            )
        from dataclasses import asdict

        cache = {key: asdict(annotation) for key, annotation in result.items()}
        (self.cache_dir / "vep_annotations.json").write_text(
            json.dumps(cache, indent=2), encoding="utf-8"
        )
        return result


class ClinVarAnnotator:
    """Exact canonical-key lookup over a small pre-indexed JSON cache."""

    def __init__(self, index_path: Path | None = None) -> None:
        self.index: dict[str, Any] = {}
        if index_path and index_path.exists() and index_path.suffix == ".json":
            self.index = json.loads(index_path.read_text(encoding="utf-8"))

    def annotate(self, variant: VariantRecord) -> dict[str, Any]:
        value = dict(self.index.get(variant.key, {}))
        significance = str(value.get("CLNSIG", ""))
        if "conflict" in significance.lower():
            value["warning"] = (
                "ClinVar informa interpretaciones conflictivas; se conserva el valor original."
            )
        return value
