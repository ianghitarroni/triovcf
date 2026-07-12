"""Allow `python -m triovcf` without relying on the scripts directory being in PATH."""

from .cli import cli

if __name__ == "__main__":
    cli()
