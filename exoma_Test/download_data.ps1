$ErrorActionPreference = "Stop"
$url = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/AshkenazimTrio/analysis/OsloUniversityHospital_Exome_GATK_jointVC_11242015/HG002-HG003-HG004.jointVC.filter.vcf"
$output = Join-Path $PSScriptRoot "HG002-HG003-HG004.jointVC.filter.vcf"
$expected = "A552B7AF1999F6B372DB9CEBBC96E025133EA70F7C483B7587FA866F97726E35"
curl.exe -L --fail --show-error --output $output $url
$actual = (Get-FileHash -LiteralPath $output -Algorithm SHA256).Hash
if ($actual -ne $expected) {
    throw "Checksum mismatch. Expected $expected, received $actual"
}
Write-Host "GIAB WES trio downloaded and verified: $output"
