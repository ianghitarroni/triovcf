import json
from pathlib import Path

from triovcf import AnalysisConfig, run_analysis

ROOT = Path(__file__).parents[1]


def test_synthetic_demo(tmp_path):
    result = run_analysis(
        AnalysisConfig(
            vcf=ROOT / "examples/synthetic_trio.vcf", proband_sex="male", output_dir=tmp_path
        )
    )
    observed = {f.trio.variant.key: f.inheritance.code for f in result.findings}
    expected = json.loads((ROOT / "examples/expected_results.json").read_text())
    assert observed | expected == observed
    assert result.compound_het_candidates
    assert result.output_files["trio-vcf-results.zip"].exists()
