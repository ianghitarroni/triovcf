# Trio VCF Explorer

Herramienta educativa y reproducible para explorar variantes germinales pequeñas en tríos. La CLI,
la GUI Gradio y Colab usan el mismo motor `run_analysis(config)`.

```bash
python -m pip install -e .
triovcf demo --output demo-results
```

El resultado incluye HTML autocontenido, CSV, controles de calidad, configuración, manifest y ZIP.
La ausencia de una posición nunca se interpreta automáticamente como `0/0`. El modo exoma es el
predeterminado y acepta BED; sin BED solo se describen las variantes presentes en el VCF.

**No es una herramienta diagnóstica**, no clasifica ACMG ni confirma patogenicidad. El ejemplo es
sintético y no contiene datos humanos reales. Consulta [README.md](README.md) para instalación,
entradas, salidas, privacidad, arquitectura, limitaciones y roadmap completos.

