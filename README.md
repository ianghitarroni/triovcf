# Trio VCF Explorer

Educational analysis of small germline variants in a father-mother-proband trio. One command
produces a scientific HTML report, complete CSV files, quality metadata and a reproducible ZIP.

> Research and education only. This software does not diagnose disease or classify pathogenicity.

## Google Colab (recommended for students)

[![Open in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Iandel24/triovcf/blob/main/notebooks/TrioVCF_Explorer_Colab.ipynb)

No local Python installation is required:

1. Open the notebook with the **Open in Colab** button.
2. Run the installation cell with **▶**.
3. Run the educational demo or launch the interface to upload a multisample VCF.

The demo uses synthetic variants and downloads `summary.html`. A custom VCF requires the exact
father, mother and proband sample IDs. Avoid uploading identifying or sensitive data to a shared
runtime.

## Fastest start

Requires Python 3.11 or newer.

```bash
git clone https://github.com/Iandel24/triovcf.git
cd triovcf
python -m pip install -e .
python -m triovcf demo
```

Open `demo-results/summary.html`.

This `python -m triovcf` form works even when the Python Scripts directory is not in `PATH`.

## Run a multisample trio VCF

List the exact sample IDs first:

```bash
python -m triovcf samples trio.vcf.gz
```

```bash
python -m triovcf run \
  --vcf trio.vcf.gz \
  --father-id FATHER --mother-id MOTHER --proband-id CHILD \
  --proband-sex male --assembly GRCh38 \
  --output results
```

Functional annotation is enabled by default and sends only candidate coordinates, alleles and
assembly to Ensembl:

```bash
python -m triovcf run ... --vep-max-variants 500
```

For a fully local run without web annotation, use `--no-annotate-vep`.

The report then includes affected gene, a short gene description, predicted variant consequence,
impact, transcript, MANE/canonical status, HGVS, exon/intron, protein change and available population
frequency. Sample IDs and full VCF files are not sent.

## Adjust technical filters

```bash
python -m triovcf run ... \
  --min-dp 10 --min-gq 20 --min-alt-depth 3 \
  --het-ab-min 0.20 --het-ab-max 0.80 --require-pass
```

These are configurable technical defaults, not clinical rules. GQ 20 and heterozygous allele
balance 0.20-0.80 are supported by family-based filtering research; depth depends on capture,
sequencer, caller and study design. See [filtering evidence](docs/filtering_evidence.md).

## Graphical interface

```bash
python -m pip install -e ".[gui]"
python -m triovcf.gui
```

The GUI exposes input mapping, technical thresholds, VEP annotation and export settings.

## Real public exome test

The repository includes instructions and a verified downloader for the public GIAB Ashkenazi trio:

```powershell
powershell -ExecutionPolicy Bypass -File exoma_Test\download_data.ps1
```

Or download, analyze, annotate and open the report in one step:

```powershell
powershell -ExecutionPolicy Bypass -File exoma_Test\run_analysis.ps1
```

## Outputs

- `summary.html`: self-contained scientific report with client-side filtering, sorting, pagination and filtered CSV export.
- `all_variants.csv`: every evaluated variant.
- `candidate_variants.csv`: technically informative candidates.
- `compound_heterozygous_candidates.csv`: all inferred parental-origin pairs.
- `quality_control.json`, `analysis_config.json`, `run_manifest.json`.
- `trio-vcf-results.zip`: portable result bundle.

## Important behavior and limits

- An absent record is never inferred as `0/0`.
- Exome is the default. Without BED, only variants present in the VCF are described.
- GRCh37 and GRCh38 are supported without coordinate lift-over.
- Small SNVs/indels only; no CNV/SV, repeats, mosaicism, mitochondrial, somatic or ACMG analysis.
- Annotation failure never stops inheritance analysis.
- Examples contain no real clinical data.

Developer checks: `python -m pytest`, `python -m ruff check .`, `python -m black --check .`,
`python -m mypy`.
