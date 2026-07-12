from pathlib import Path

from triovcf.annotations import EnsemblVEPClient
from triovcf.models import VariantRecord


def test_vep_selects_mane_and_adds_gene_function(tmp_path: Path, monkeypatch):
    client = EnsemblVEPClient("GRCh38", tmp_path, batch_size=10)
    variant = VariantRecord("GRCh38", "1", 100, "A", "G")

    def fake_request(path, payload, params=None):
        if path == "/lookup/id":
            return {"ENSG1": {"description": "Example DNA repair protein [Source:HGNC]"}}
        return [
            {
                "variant_class": "SNV",
                "most_severe_consequence": "missense_variant",
                "colocated_variants": [
                    {
                        "frequencies": {
                            "A": {"gnomadg": 0.99},
                            "G": {"gnomade": 0.0002},
                        }
                    }
                ],
                "transcript_consequences": [
                    {
                        "gene_id": "ENSG1",
                        "gene_symbol": "DEMO",
                        "transcript_id": "ENST_OTHER",
                        "impact": "HIGH",
                        "consequence_terms": ["stop_gained"],
                    },
                    {
                        "gene_id": "ENSG1",
                        "gene_symbol": "DEMO",
                        "transcript_id": "ENST_MANE",
                        "mane_select": "NM_000001.1",
                        "canonical": 1,
                        "impact": "MODERATE",
                        "consequence_terms": ["missense_variant"],
                        "hgvsc": "ENST_MANE:c.1A>G",
                        "hgvsp": "ENSP:p.Lys1Arg",
                        "biotype": "protein_coding",
                    },
                ],
            }
        ]

    monkeypatch.setattr(client, "_request", fake_request)
    annotation = client.annotate([variant])[variant.key]
    assert annotation.gene_symbol == "DEMO"
    assert annotation.gene_description == "Example DNA repair protein"
    assert annotation.transcript_id == "ENST_MANE"
    assert annotation.most_severe_consequence == "missense_variant"
    assert annotation.population_af == 0.0002
    assert (tmp_path / "vep_annotations.json").exists()


def test_vep_failure_is_recoverable(tmp_path: Path, monkeypatch):
    client = EnsemblVEPClient("GRCh37", tmp_path)
    variant = VariantRecord("GRCh37", "1", 100, "A", "G")
    monkeypatch.setattr(client, "_request", lambda *args, **kwargs: None)
    annotation = client.annotate([variant])[variant.key]
    assert annotation.warnings
