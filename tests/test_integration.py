import json
from pathlib import Path
from triovcf import AnalysisConfig, run_analysis

ROOT = Path(__file__).parents[1]


def test_synthetic_demo(tmp_path):
    result = run_analysis(
        AnalysisConfig(
            vcf=ROOT / "examples/synthetic_trio.vcf",
            proband_sex="male",
            annotate_vep=False,
            output_dir=tmp_path,
        )
    )
    observed = {f.trio.variant.key: f.inheritance.code for f in result.findings}
    expected = json.loads((ROOT / "examples/expected_results.json").read_text())
    assert observed | expected == observed
    assert result.compound_het_candidates
    assert result.output_files["trio-vcf-results.zip"].exists()
    html = result.output_files["summary.html"].read_text(encoding="utf-8")
    assert "Resumen del an&aacute;lisis" in html
    assert "Clasificaci&oacute;n de herencia" in html
    assert "Variantes priorizadas" in html
    assert 'id="variant-explorer-source"' in html
    assert "frame.srcdoc = source.innerHTML" in html
    assert "Todos los datos y controles" in html
    assert "no diagn&oacute;stico" in html
    assert "Candidatos prioritarios" in html
    assert "Excluir tríos con genotipos idénticos" in html
    assert "Exportar CSV" in html
    assert "El AB mínimo no puede ser mayor" in html
    assert "variant_explorer.html" not in result.output_files
    assert not (tmp_path / "variant_explorer.html").exists()
