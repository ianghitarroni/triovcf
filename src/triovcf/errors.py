"""User-facing domain exceptions."""


class TrioVCFError(Exception):
    """Base error for recoverable application failures."""


class InputValidationError(TrioVCFError):
    pass


class AssemblyMismatchError(TrioVCFError):
    pass


class SampleMappingError(TrioVCFError):
    pass


class MissingGenotypeFieldError(TrioVCFError):
    pass


class AnnotationServiceError(TrioVCFError):
    pass


class NormalizationError(TrioVCFError):
    pass


class UnsupportedVariantError(TrioVCFError):
    pass
