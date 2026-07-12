"""Gradio Blocks adapter; scientific logic remains in the engine."""

from pathlib import Path

from .engine import run_analysis
from .models import AnalysisConfig, QualityConfig

CSS = """
:root{--body-background-fill:#f4f6f2;--body-text-color:#17201e;--primary-500:#075d54;--primary-600:#064b44;--border-color-primary:#d8dfdb}body,.gradio-container{background:#f4f6f2!important;color:#17201e!important;font-family:Georgia,"Times New Roman",serif!important}.gradio-container{max-width:1320px!important;padding:28px!important}h1,h2,h3,.prose{font-family:Georgia,"Times New Roman",serif!important}.prose h1{font-size:34px!important;font-weight:500!important;letter-spacing:-.02em!important}.primary{background:#075d54!important;border-color:#075d54!important}.panel{border:1px solid #d8dfdb!important;border-radius:5px!important;background:#fff!important;box-shadow:0 12px 30px rgba(23,32,30,.05)!important;padding:8px!important}.scientific-note{border-left:3px solid #8a6116!important;background:#fbf6e9!important;padding:10px 14px!important;font-size:13px!important}.results-title{margin-top:22px!important;border-bottom:1px solid #9caaa5!important}button{font-weight:600!important}
"""


def build_app():
    import gradio as gr

    def analyze(
        vcf,
        father,
        mother,
        child,
        sex,
        scope,
        assembly,
        min_dp,
        min_gq,
        min_alt_depth,
        ab_min,
        ab_max,
        require_pass,
        annotate_vep,
        vep_max,
        output,
    ):
        if not vcf:
            return "ERROR - seleccione un VCF", [], None
        if ab_min > ab_max:
            return "ERROR - AB minimo no puede superar AB maximo", [], None
        result = run_analysis(
            AnalysisConfig(
                vcf=Path(vcf),
                father_id=father,
                mother_id=mother,
                proband_id=child,
                proband_sex=sex,
                analysis_scope=scope,
                assembly=assembly,
                annotate_vep=annotate_vep,
                vep_max_variants=int(vep_max),
                output_dir=Path(output),
                quality=QualityConfig(
                    min_dp=int(min_dp),
                    min_gq=float(min_gq),
                    min_alt_depth=int(min_alt_depth),
                    het_ab_min=float(ab_min),
                    het_ab_max=float(ab_max),
                    require_pass=require_pass,
                ),
            )
        )
        rows = [
            [
                finding.trio.variant.key,
                finding.annotation.gene_symbol or "",
                finding.annotation.most_severe_consequence or "",
                finding.annotation.gene_description or "",
                finding.inheritance.label,
                finding.inheritance.confidence,
            ]
            for finding in result.findings[:1000]
        ]
        return (
            f"PASS - {result.summary}",
            rows,
            str(result.output_files["trio-vcf-results.zip"]),
        )

    with gr.Blocks(css=CSS, title="Trio VCF Explorer") as app:
        gr.Markdown(
            "# Trio VCF Explorer\nAnálisis reproducible de variantes germinales en tríos. "
            "Los resultados y su evidencia técnica son el centro de esta interfaz."
        )
        gr.Markdown(
            "**Uso educativo y de investigación; no diagnóstico.** El VCF se procesa localmente. "
            "Al activar Ensembl VEP se envían coordenadas, alelos y ensamblado, pero no IDs de "
            "muestras ni el VCF completo.",
            elem_classes="scientific-note",
        )
        with gr.Row():
            with gr.Column(elem_classes="panel"):
                gr.Markdown("## Entrada")
                vcf = gr.File(label="VCF multimuesta", type="filepath")
                father = gr.Textbox("FATHER", label="ID del padre")
                mother = gr.Textbox("MOTHER", label="ID de la madre")
                child = gr.Textbox("CHILD", label="ID del probando")
                sex = gr.Radio(
                    ["male", "female", "unknown"], value="unknown", label="Sexo del probando"
                )
                scope = gr.Radio(["exome", "genome"], value="exome", label="Alcance")
                assembly = gr.Radio(["GRCh37", "GRCh38"], value="GRCh38", label="Ensamblado")
            with gr.Column(elem_classes="panel"):
                gr.Markdown("## Filtros técnicos")
                min_dp = gr.Number(10, minimum=0, precision=0, label="DP mínimo")
                min_gq = gr.Number(20, minimum=0, label="GQ mínimo")
                min_alt_depth = gr.Number(3, minimum=0, precision=0, label="AD ALT mínimo")
                with gr.Row():
                    ab_min = gr.Number(0.20, minimum=0, maximum=1, label="AB mínimo")
                    ab_max = gr.Number(0.80, minimum=0, maximum=1, label="AB máximo")
                require_pass = gr.Checkbox(True, label="Requerir FILTER=PASS")
                gr.Markdown(
                    "Defaults educativos: GQ 20 y AB 0.20-0.80 estan respaldados por estudios "
                    "de filtrado en trios, pero deben ajustarse al protocolo y no son criterios clinicos."
                )
            with gr.Column(elem_classes="panel"):
                gr.Markdown("## Anotacion funcional")
                annotate_vep = gr.Checkbox(True, label="Anotar candidatos con Ensembl VEP")
                vep_max = gr.Number(500, minimum=1, precision=0, label="Máximo de candidatos VEP")
                output = gr.Textbox("results", label="Directorio de salida")
                gr.Markdown(
                    "VEP agrega gen, descripcion funcional del gen, consecuencia, impacto, "
                    "transcrito, HGVS, exon/intron, cambio proteico y frecuencia poblacional disponible."
                )
        button = gr.Button("Ejecutar análisis", variant="primary")
        gr.Markdown("## Resultados", elem_classes="results-title")
        status = gr.Textbox(label="Estado")
        table = gr.Dataframe(
            headers=[
                "variant_id",
                "gene",
                "variant_consequence",
                "gene_function",
                "inheritance",
                "confidence",
            ],
            interactive=False,
        )
        archive = gr.File(label="Paquete de resultados")
        button.click(
            analyze,
            [
                vcf,
                father,
                mother,
                child,
                sex,
                scope,
                assembly,
                min_dp,
                min_gq,
                min_alt_depth,
                ab_min,
                ab_max,
                require_pass,
                annotate_vep,
                vep_max,
                output,
            ],
            [status, table, archive],
        )
    return app


if __name__ == "__main__":
    build_app().launch()
