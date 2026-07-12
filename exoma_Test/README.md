# GIAB Ashkenazi trio — real public WES test data

This directory contains a public whole-exome joint VCF from the NIST Genome in a Bottle
Ashkenazi trio. It is reference material, not a clinical case.

- Proband/son: HG002 / NA24385
- Father: HG003 / NA24149
- Mother: HG004 / NA24143
- Platform: Illumina HiSeq 2500, 150 bp paired-end
- Capture: Agilent SureSelect Human All Exon V5
- Reference: b37 decoy (`GRCh37` in Trio VCF Explorer)
- Calling: GATK HaplotypeCaller joint calling
- Local VCF: `HG002-HG003-HG004.jointVC.filter.vcf`
- SHA-256: `A552B7AF1999F6B372DB9CEBBC96E025133EA70F7C483B7587FA866F97726E35`

Official source:

`https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/OsloUniversityHospital_Exome_GATK_jointVC_11242015/`

Run from the repository root in PowerShell:

```powershell
powershell -ExecutionPolicy Bypass -File exoma_Test\run_analysis.ps1
```

The script downloads the VCF if needed, applies the documented educational filters, annotates the
first 500 prioritized candidates with VEP, generates the outputs and opens the HTML report.

Equivalent manual command:

```powershell
python -m triovcf run `
  --vcf "exoma_Test\HG002-HG003-HG004.jointVC.filter.vcf" `
  --father-id "Sample_Diag-excap51-HG003-EEogPU" `
  --mother-id "Sample_Diag-excap51-HG004-EEogPU" `
  --proband-id "Sample_Diag-excap51-HG002-EEogPU" `
  --proband-sex male `
  --scope exome `
  --assembly GRCh37 `
  --output "exoma_Test\results"
```

To add functional annotation for the first 500 technically informative candidates, append:

```powershell
  --annotate-vep --vep-max-variants 500
```

This sends candidate coordinates, alleles and assembly to Ensembl. It does not send sample IDs or
the complete VCF. Start with 50-100 variants when testing connectivity or API rate limits.

No BED is bundled because the official capture interval list is large and uses Picard interval-list
format rather than BED. The run therefore evaluates variants present in the joint exome VCF and
will explicitly warn that complete exome coverage is not asserted.
