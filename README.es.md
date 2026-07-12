# Trio VCF Explorer

Analiza variantes germinales pequeñas de un trío padre-madre-probando y genera un informe HTML,
CSV completos, controles de calidad y un ZIP reproducible.

> Uso educativo y de investigación. No diagnostica ni clasifica patogenicidad.

## Usar en Google Colab (recomendado para estudiantes)

[![Abrir en Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/Iandel24/triovcf/blob/main/notebooks/TrioVCF_Explorer_Colab.ipynb)

No hace falta instalar Python:

1. Abre el notebook con el botón **Abrir en Colab**.
2. Ejecuta la celda de instalación con **▶**.
3. Ejecuta la demo educativa o abre la interfaz para subir un VCF multimuesta.

La demo utiliza variantes sintéticas y descarga `summary.html`. Para un VCF propio necesitarás
los IDs exactos del padre, la madre y el probando. Evita subir información identificatoria o datos
sensibles a un entorno compartido.

## Inicio rápido

Requiere Python 3.11 o posterior.

```powershell
git clone https://github.com/Iandel24/triovcf.git
cd triovcf
python -m pip install -e .
python -m triovcf demo
Start-Process "demo-results\summary.html"
```

Usar `python -m triovcf` evita los problemas de `triovcf.exe` y `PATH` en Windows.

## Ejecutar un VCF multimuesta

Primero consulta los IDs exactos de las muestras:

```powershell
python -m triovcf samples "trio.vcf.gz"
```

```powershell
python -m triovcf run `
  --vcf "trio.vcf.gz" `
  --father-id FATHER --mother-id MOTHER --proband-id CHILD `
  --proband-sex male --assembly GRCh38 `
  --output results
```

La anotación funcional está activada por defecto:

```powershell
python -m triovcf run ... --vep-max-variants 500
```

Para ejecutar completamente en local y sin consultas web, utiliza `--no-annotate-vep`.

VEP agrega gen afectado, descripción funcional del gen, consecuencia, impacto, transcrito,
MANE/canónico, HGVS, exón/intrón, proteína y frecuencia poblacional disponible. Solo se envían
coordenadas, alelos y ensamblado; no sample IDs ni el VCF completo.

El reporte único `summary.html` incluye el explorador completo y permite filtrar por gen,
consecuencia, impacto, herencia, genotipos, calidad, cromosoma, DP, GQ, AB y frecuencia poblacional.
También permite ordenar, paginar, cambiar registros por página y exportar el subconjunto filtrado.

## Modificar filtros

```powershell
python -m triovcf run ... `
  --min-dp 10 --min-gq 20 --min-alt-depth 3 `
  --het-ab-min 0.20 --het-ab-max 0.80 --require-pass
```

Son filtros técnicos configurables, no reglas clínicas. Consulta
[la evidencia y los perfiles sugeridos](docs/filtering_evidence.md).

## Interfaz gráfica

```powershell
python -m pip install -e ".[gui]"
python -m triovcf.gui
```

## Exoma público de prueba

```powershell
powershell -ExecutionPolicy Bypass -File exoma_Test\download_data.ps1
```

Descargar, analizar, anotar y abrir el reporte en un solo paso:

```powershell
powershell -ExecutionPolicy Bypass -File exoma_Test\run_analysis.ps1
```

Una posición ausente nunca se interpreta como `0/0`. El proyecto analiza SNV/indels pequeños y
no realiza diagnóstico, ACMG, CNV/SV, repeticiones, mosaicismo ni variant calling.
