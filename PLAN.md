# Trio VCF Explorer — implementation plan

## Contracts

- `run_analysis(config: AnalysisConfig) -> AnalysisResult` is the only application entry point.
- Input adapters provide either one multisample VCF/BCF plus sample mapping, or three individual VCF/gVCFs.
- Variant absence in an ordinary VCF is represented as `missing_record`; only an explicit usable gVCF reference block can establish `hom_ref`.
- Outputs are streamed into CSV/JSON/HTML files and a reproducible ZIP bundle.

## Delivery sequence

1. Typed domain models, validation errors, genotype and quality contracts.
2. Synthetic, non-human trio fixture and expected classifications.
3. Pure inheritance rules, X/PAR handling and compound-heterozygous pairing.
4. Streaming VCF ingestion, BED filtering and conservative normalization validation.
5. Optional, failure-tolerant VEP and local ClinVar adapters.
6. Report/export service, CLI, Gradio adapter and Colab adapter.
7. Unit/integration tests, lint/type configuration, CI and documentation.

## MVP boundaries

Small germline SNVs/indels only. No diagnosis, pathogenicity inference, ACMG classification,
CNV/SV/repeat/mosaic/mitochondrial/somatic analysis, coordinate lift-over, or variant calling.

