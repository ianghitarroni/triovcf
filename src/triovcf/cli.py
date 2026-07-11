"""Command-line adapter."""

from pathlib import Path
from typing import Literal, cast

import click

from .engine import run_analysis
from .errors import TrioVCFError
from .models import AnalysisConfig
from .version import __version__


@click.group()
def cli() -> None:
    """Educational germline trio VCF exploration."""


@cli.command("version")
def version_cmd() -> None:
    click.echo(__version__)


@cli.command()
@click.option("--vcf", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--father-id", required=True)
@click.option("--mother-id", required=True)
@click.option("--proband-id", required=True)
@click.option("--proband-sex", type=click.Choice(["male", "female", "unknown"]), default="unknown")
@click.option("--scope", "analysis_scope", type=click.Choice(["exome", "genome"]), default="exome")
@click.option("--assembly", type=click.Choice(["GRCh37", "GRCh38"]), default="GRCh38")
@click.option("--bed", type=click.Path(path_type=Path, exists=True))
@click.option("--annotate-vep", is_flag=True)
@click.option("--output", "output_dir", type=click.Path(path_type=Path), default="results")
def run(
    vcf: Path,
    father_id: str,
    mother_id: str,
    proband_id: str,
    proband_sex: str,
    analysis_scope: str,
    assembly: str,
    bed: Path | None,
    annotate_vep: bool,
    output_dir: Path,
) -> None:
    """Run the shared analysis engine over a multisample VCF."""
    try:
        config = AnalysisConfig(
            vcf=vcf,
            father_id=father_id,
            mother_id=mother_id,
            proband_id=proband_id,
            proband_sex=cast(Literal["male", "female", "unknown"], proband_sex),
            analysis_scope=cast(Literal["exome", "genome"], analysis_scope),
            assembly=cast(Literal["GRCh37", "GRCh38"], assembly),
            bed=bed,
            annotate_vep=annotate_vep,
            output_dir=output_dir,
        )
        click.echo(
            "Validando archivos → Leyendo variantes → Clasificando herencia → Generando reporte"
        )
        result = run_analysis(config)
    except TrioVCFError as exc:
        raise click.ClickException(str(exc)) from exc
    click.echo(f"Resumen: {result.summary}")
    click.echo(f"Resultados: {output_dir.resolve()}")


@cli.command()
@click.option("--output", "output_dir", type=click.Path(path_type=Path), default="demo-results")
def demo(output_dir: Path) -> None:
    """Run the bundled synthetic trio without web APIs."""
    path = Path(__file__).parents[2] / "examples" / "synthetic_trio.vcf"
    result = run_analysis(
        AnalysisConfig(
            vcf=path,
            father_id="FATHER",
            mother_id="MOTHER",
            proband_id="CHILD",
            proband_sex="male",
            output_dir=output_dir,
        )
    )
    click.echo(
        f"Demo completa: {result.summary}\nZIP: {result.output_files['trio-vcf-results.zip']}"
    )


@cli.command()
@click.argument("vcf", type=click.Path(path_type=Path, exists=True))
def validate(vcf: Path) -> None:
    """Validate that a VCF has a readable header."""
    text = vcf.read_text(encoding="utf-8", errors="replace")[:10000]
    if "#CHROM" not in text:
        raise click.ClickException("No se encontró una cabecera VCF #CHROM.")
    click.echo("PASS — cabecera VCF reconocida")
