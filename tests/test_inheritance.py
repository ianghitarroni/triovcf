from triovcf.genotypes import make_call
from triovcf.inheritance import classify_inheritance, find_compound_hets, in_par
from triovcf.models import (
    InheritanceResult,
    TrioCall,
    VariantAnnotation,
    VariantFinding,
    VariantRecord,
)


def trio(f, m, p, chrom="1", pos=100, quality="quality_pass"):
    t = TrioCall(
        VariantRecord("GRCh38", chrom, pos, "A", "G"),
        make_call("F", f, 30, 60, (15, 15)),
        make_call("M", m, 30, 60, (15, 15)),
        make_call("P", p, 30, 60, (15, 15)),
        quality,
    )
    return t


def test_de_novo():
    assert classify_inheritance(trio("0/0", "0/0", "0/1")).code == "de_novo_candidate"


def test_recessive():
    assert classify_inheritance(trio("0/1", "0/1", "1/1")).code == "autosomal_recessive_homozygous"


def test_maternal():
    assert classify_inheritance(trio("0/0", "0/1", "0/1")).code == "maternal_inherited"


def test_paternal():
    assert classify_inheritance(trio("0/1", "0/0", "0/1")).code == "paternal_inherited"


def test_mendelian_error():
    assert classify_inheritance(trio("1/1", "1/1", "0/0")).code == "mendelian_inconsistency"


def test_x_maternal():
    assert (
        classify_inheritance(trio("0", "0/1", "1", "X", 5_000_000), "male").code
        == "x_linked_maternal"
    )


def test_par_boundaries():
    assert in_par("GRCh38", 10_001) and not in_par("GRCh38", 5_000_000)


def test_compound_het_all_pairs():
    a, b = trio("0/0", "0/1", "0/1"), trio("0/1", "0/0", "0/1", pos=200)
    x = VariantFinding(
        a,
        InheritanceResult("maternal_inherited", "m", "high"),
        VariantAnnotation(gene_symbol="GENE"),
    )
    y = VariantFinding(
        b,
        InheritanceResult("paternal_inherited", "p", "high"),
        VariantAnnotation(gene_symbol="GENE"),
    )
    assert find_compound_hets([x, y])[0]["classification"] == "compound_het_in_trans_inferred"
