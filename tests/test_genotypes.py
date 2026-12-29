import pytest

from triovcf.genotypes import genotype_state, make_call


@pytest.mark.parametrize(
    ("gt", "state"),
    [
        ("0/0", "hom_ref"),
        ("0/1", "heterozygous"),
        ("1/0", "heterozygous"),
        ("1/1", "hom_alt"),
        ("0|1", "heterozygous"),
        ("./.", "no_call"),
        ("0/.", "partially_called"),
        ("0", "hemizygous_ref"),
        ("1", "hemizygous_alt"),
        ("0/2", "unsupported"),
    ],
)
def test_genotype_states(gt, state):
    assert genotype_state(gt) == state


def test_allele_balance():
    assert make_call("x", "0/1", ad=(12, 8)).allele_balance == 0.4


def test_absent_is_missing_not_hom_ref():
    assert make_call("x", None, explicit_record=False).genotype_state == "missing_record"
