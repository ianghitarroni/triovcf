"""Command-line adapter."""

from pathlib import Path
from typing import Literal, cast

import click

from .engine import run_analysis
from .errors import TrioVCFError
from .models import AnalysisConfig, QualityConfig
from .version import __version__
from .vcf import list_vcf_samples


@click.group()
def cli() -> None:
    """Educational germline trio VCF exploration."""


@cli.command("version")
def version_cmd() -> None:
    click.echo(__version__)


@cli.command()
@click.argument("vcf", type=click.Path(path_type=Path, exists=True))
def samples(vcf: Path) -> None:
    """List sample IDs available for father/mother/proband mapping."""
    try:
        identifiers = list_vcf_samples(vcf)
    except TrioVCFError as exc:
        raise click.ClickException(str(exc)) from exc
    if not identifiers:
        raise click.ClickException("El VCF no contiene muestras.")
    click.echo("\n".join(identifiers))


@cli.command()
@click.option("--vcf", type=click.Path(path_type=Path, exists=True), required=True)
@click.option("--father-id", required=True)
@click.option("--mother-id", required=True)
@click.option("--proband-id", required=True)
@click.option("--proband-sex", type=click.Choice(["male", "female", "unknown"]), default="unknown")
@click.option("--scope", "analysis_scope", type=click.Choice(["exome", "genome"]), default="exome")
@click.option("--assembly", type=click.Choice(["GRCh37", "GRCh38"]), default="GRCh38")
@click.option("--bed", type=click.Path(path_type=Path, exists=True))
@click.option("--annotate-vep/--no-annotate-vep", default=True, show_default=True)
@click.option("--vep-max-variants", type=click.IntRange(1), default=500, show_default=True)
@click.option("--min-dp", type=click.IntRange(0), default=10, show_default=True)
@click.option("--min-gq", type=click.FloatRange(0), default=20.0, show_default=True)
@click.option("--min-alt-depth", type=click.IntRange(0), default=3, show_default=True)
@click.option("--het-ab-min", type=click.FloatRange(0, 1), default=0.20, show_default=True)
@click.option("--het-ab-max", type=click.FloatRange(0, 1), default=0.80, show_default=True)
@click.option("--require-pass/--allow-filtered", default=True, show_default=True)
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
    vep_max_variants: int,
    min_dp: int,
    min_gq: float,
    min_alt_depth: int,
    het_ab_min: float,
    het_ab_max: float,
    require_pass: bool,
    output_dir: Path,
) -> None:
    """Run the shared analysis engine over a multisample VCF."""
    try:
        if het_ab_min > het_ab_max:
            raise click.ClickException("--het-ab-min no puede ser mayor que --het-ab-max.")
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
            vep_max_variants=vep_max_variants,
            output_dir=output_dir,
            quality=QualityConfig(
                min_dp=min_dp,
                min_gq=min_gq,
                min_alt_depth=min_alt_depth,
                het_ab_min=het_ab_min,
                het_ab_max=het_ab_max,
                require_pass=require_pass,
            ),
        )
        click.echo(
            "Validando archivos -> Leyendo variantes -> Clasificando herencia -> Generando reporte"
        )
        if annotate_vep:
            click.echo(
                "Aviso VEP: se enviaran coordenadas, alelos y ensamblado a Ensembl; "
                "no se enviaran sample IDs ni el VCF completo."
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
            annotate_vep=False,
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
        raise click.ClickException("No se encontro una cabecera VCF #CHROM.")
    click.echo("PASS - cabecera VCF reconocida")
