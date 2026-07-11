"""Gradio Blocks adapter; scientific logic remains in the engine."""

from pathlib import Path

from .engine import run_analysis
from .models import AnalysisConfig

CSS = """
:root{--ink:#183f42;--paper:#f4f0e5;--amber:#b27726}body,.gradio-container{background:var(--paper)!important;color:var(--ink)!important}.gradio-container{max-width:1180px!important}h1,h2{font-family:Georgia,serif!important;letter-spacing:-.02em}.lab-rule{border-top:3px double var(--ink);padding-top:18px}.primary{background:var(--ink)!important;border-color:var(--ink)!important}.panel{border:1px solid #cbc3b2!important;border-radius:2px!important;background:#fffdf7!important;box-shadow:none!important}
"""


def build_app():
    import gradio as gr

    def analyze(vcf, father, mother, child, sex, scope, assembly, output):
        if not vcf:
            return "ERROR — seleccione un VCF", [], None
        result = run_analysis(
            AnalysisConfig(
                vcf=Path(vcf),
                father_id=father,
                mother_id=mother,
                proband_id=child,
                proband_sex=sex,
                analysis_scope=scope,
                assembly=assembly,
                output_dir=Path(output),
            )
        )
        rows = [
            [
                f.trio.variant.key,
                f.annotation.gene_symbol or "",
                f.inheritance.label,
                f.inheritance.confidence,
                f.trio.proband.gt,
                f.trio.father.gt,
                f.trio.mother.gt,
            ]
            for f in result.findings
        ]
        return f"PASS — {result.summary}", rows, str(result.output_files["trio-vcf-results.zip"])

    with gr.Blocks(css=CSS, title="Trio VCF Explorer") as app:
        gr.Markdown(
            "# Trio VCF Explorer\n<div class='lab-rule'>Cuaderno reproducible para explorar transmisión germinal en tríos.</div>"
        )
        gr.Markdown(
            "⚠️ Herramienta educativa y de investigación; no emite diagnósticos. El VCF se procesa localmente. VEP, si se activa en futuras versiones de la interfaz, envía solo coordenadas, alelos y ensamblado."
        )
        with gr.Row():
            with gr.Column(elem_classes="panel"):
                gr.Markdown("## 01 / Entrada")
                vcf = gr.File(label="VCF multimuesta", type="filepath")
                with gr.Row():
                    father = gr.Textbox("FATHER", label="Padre")
                    mother = gr.Textbox("MOTHER", label="Madre")
                    child = gr.Textbox("CHILD", label="Probando")
            with gr.Column(elem_classes="panel"):
                gr.Markdown("## 02 / Configuración")
                sex = gr.Radio(
                    ["male", "female", "unknown"], value="unknown", label="Sexo del probando"
                )
                scope = gr.Radio(["exome", "genome"], value="exome", label="Alcance")
                assembly = gr.Radio(["GRCh37", "GRCh38"], value="GRCh38", label="Ensamblado")
                output = gr.Textbox("results", label="Directorio de salida")
        gr.Markdown(
            "GT: genotipo · DP: profundidad · GQ: calidad de genotipo · AD: profundidad por alelo · AB: fracción alternativa. Un registro ausente no equivale a 0/0."
        )
        button = gr.Button("Validar y analizar", variant="primary")
        status = gr.Textbox(label="Validación y progreso")
        table = gr.Dataframe(
            headers=[
                "variant_id",
                "gene",
                "inheritance",
                "confidence",
                "proband_gt",
                "father_gt",
                "mother_gt",
            ],
            interactive=False,
        )
        archive = gr.File(label="Paquete reproducible")
        button.click(
            analyze,
            [vcf, father, mother, child, sex, scope, assembly, output],
            [status, table, archive],
        )
    return app


if __name__ == "__main__":
    build_app().launch()
