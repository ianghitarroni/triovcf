"""Optional, isolated and failure-tolerant annotation clients."""

from __future__ import annotations

import json
import time
from pathlib import Path
from typing import Any

import requests

from .models import VariantAnnotation, VariantRecord


class EnsemblVEPClient:
    def __init__(
        self, assembly: str, cache_dir: Path, timeout: float = 20, retries: int = 2
    ) -> None:
        self.assembly, self.cache_dir, self.timeout, self.retries = (
            assembly,
            cache_dir,
            timeout,
            retries,
        )
        self.cache_dir.mkdir(parents=True, exist_ok=True)

    def annotate(self, variants: list[VariantRecord]) -> dict[str, VariantAnnotation]:
        result: dict[str, VariantAnnotation] = {}
        server = "https://rest.ensembl.org"
        payload = {"variants": [f"{v.chrom} {v.pos} . {v.ref} {v.alt} . . ." for v in variants]}
        for attempt in range(self.retries + 1):
            try:
                response = requests.post(
                    f"{server}/vep/human/region",
                    json=payload,
                    headers={"Content-Type": "application/json", "Accept": "application/json"},
                    timeout=self.timeout,
                )
                response.raise_for_status()
                for variant, item in zip(variants, response.json(), strict=False):
                    tc = (item.get("transcript_consequences") or [{}])[0]
                    result[variant.key] = VariantAnnotation(
                        gene_id=tc.get("gene_id"),
                        gene_symbol=tc.get("gene_symbol"),
                        transcript_id=tc.get("transcript_id"),
                        consequence_terms=tc.get("consequence_terms", []),
                        impact=tc.get("impact"),
                        hgvsc=tc.get("hgvsc"),
                        hgvsp=tc.get("hgvsp"),
                    )
                (self.cache_dir / "vep_response.json").write_text(
                    json.dumps(response.json(), indent=2), encoding="utf-8"
                )
                return result
            except requests.RequestException:
                if attempt == self.retries:
                    break
                time.sleep(2**attempt)
        return {
            v.key: VariantAnnotation(
                warnings=["Ensembl VEP no disponible; la variante continúa sin anotación."]
            )
            for v in variants
        }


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
