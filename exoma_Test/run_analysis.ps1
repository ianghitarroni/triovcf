$ErrorActionPreference = "Stop"
$root = Split-Path -Parent $PSScriptRoot
Set-Location $root
$vcf = "exoma_Test\HG002-HG003-HG004.jointVC.filter.vcf"
if (-not (Test-Path -LiteralPath $vcf)) {
    & "exoma_Test\download_data.ps1"
}
python -m triovcf run `
  --vcf $vcf `
  --father-id "Sample_Diag-excap51-HG003-EEogPU" `
  --mother-id "Sample_Diag-excap51-HG004-EEogPU" `
  --proband-id "Sample_Diag-excap51-HG002-EEogPU" `
  --proband-sex male `
  --scope exome `
  --assembly GRCh37 `
  --min-dp 10 `
  --min-gq 20 `
  --min-alt-depth 3 `
  --het-ab-min 0.20 `
  --het-ab-max 0.80 `
  --require-pass `
  --annotate-vep `
  --vep-max-variants 500 `
  --output "exoma_Test\results"
Start-Process "exoma_Test\results\summary.html"
