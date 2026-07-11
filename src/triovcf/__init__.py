"""Trio VCF Explorer public API."""

from .version import __version__
from .engine import run_analysis
from .models import AnalysisConfig, AnalysisResult

__all__ = ["AnalysisConfig", "AnalysisResult", "__version__", "run_analysis"]
