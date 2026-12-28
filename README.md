# Trio VCF Explorer

An educational and reproducible Python tool for exploring small germline variants in
father–mother–proband trios. It conservatively classifies technical compatibility with de novo,
homozygous recessive, parental inheritance, compound heterozygosity, X-linked transmission,
Mendelian inconsistency, low quality, and insufficient evidence.

> **Research and education only.** This software does not diagnose disease, establish
> pathogenicity, perform ACMG classification, or replace clinical validation.

## Project at a glance

[Author portfolio](https://ian-ghitarroni-portfolio.ianghitarroni.chatgpt.site/)

- **Author:** Ian Franco Ghitarroni
- **Domain:** bioinformatics, human genomics, rare-disease research and variant prioritization
- **Problem:** make family-based VCF analysis transparent, reproducible and easier to inspect without treating a genotype pattern as a clinical diagnosis.
- **Implementation:** Python analysis engine with command-line, Gradio GUI and Colab interfaces; conservative inheritance and quality rules; optional Ensembl VEP annotation; local processing by default.
- **Deliverables:** self-contained HTML report, candidate and quality-control tables, configuration and provenance manifests, and a synthetic demonstration.
- **Engineering practices:** separation of scientific logic from I/O and reporting, shared analysis API, test suite and explicit scientific assumptions.

Start with the synthetic demo below, or review the [scientific decisions](docs/scientific_decisions.md) for the evidence and limitations behind the classifications.

## Install and run the synthetic demo

```bash
python -m pip install -e .
triovcf demo --output demo-results
```

Launch the shared-engine GUI with optional dependencies:

```bash
python -m pip install -e ".[gui,vcf]"
python -m triovcf.gui
```

Run a multisample exome VCF:

```bash
triovcf run --vcf trio.vcf.gz --father-id FATHER --mother-id MOTHER \
  --proband-id CHILD --proband-sex male --assembly GRCh38 --scope exome \
  --bed capture.bed --output results
```

The output bundle contains `summary.html`, all/candidate CSVs, compound-het candidates,
quality/config/manifest JSON, warnings and a log. The HTML report is self-contained.

## Inputs, scope and privacy

The primary input is a mapped multisample VCF. Exome is the default; without BED the program
describes only variants present in the VCF and never claims complete exome coverage. Genome mode
uses the same streaming reader and is limited to small SNVs/indels. Coordinates and alleles are
sent to Ensembl only after VEP is explicitly enabled; sample identifiers and whole VCFs are not.
Local processing is otherwise the default.

Missing records are never inferred to be `0/0`. GRCh37 and GRCh38 are supported without lift-over.
Normalization validation is conservative; reference-guided `bcftools norm` is planned for the next
minor release.

## Architecture

CLI, Gradio and Colab are adapters around one API:

```python
from triovcf import AnalysisConfig, run_analysis
result = run_analysis(AnalysisConfig(vcf="trio.vcf"))
```

Pure genotype, quality and inheritance functions are separated from I/O, annotation and reporting.
See [scientific decisions](docs/scientific_decisions.md) and [plan](PLAN.md).

## Current limitations and roadmap

The MVP excludes CNV/SV, repeat expansions, mosaicism, mitochondrial heteroplasmy, aneuploidy,
somatic analysis, FASTQ/BAM calling, clinical claims and automatic ACMG. Three-file gVCF merging,
full local ClinVar VCF indexing, reference-guided normalization and richer dashboard plots are the
next milestones. Examples are entirely synthetic.

Run quality checks with `pytest`, `ruff check .`, `black --check .`, and `mypy`.

