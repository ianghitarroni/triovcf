# Evidence behind the educational filter defaults

Filters reduce technical artifacts; they do not establish pathogenicity. Thresholds must be adapted
to capture kit, sequencing platform, caller, coverage distribution and study goals.

## Default exploratory profile

- GQ >= 20 for each called family member.
- Heterozygous AB between 0.20 and 0.80.
- DP >= 10 and ALT depth >= 3 as conservative, editable engineering defaults.
- Require VCF `FILTER=PASS`.

Pedersen et al. evaluated 149 exome trios and an independent 36-trio cohort. GQ >=20 and AB
0.20-0.80 removed many apparent Mendelian violations while retaining 98.6% of transmitted variants.
They emphasize that depth was less useful as an exome default than GQ and AB, although it can still
be valuable depending on the cohort. They also recommend using predicted impact as an annotation
rather than a strict exome filter.

## More stringent de novo review profile

A published exome de novo analysis used GQ >=50, DP >20 and proband AB 0.30-0.70 to reduce false
positive candidates. This can be reproduced with CLI options, but is deliberately not the default:

```bash
python -m triovcf run ... --min-dp 21 --min-gq 50 --het-ab-min 0.30 --het-ab-max 0.70
```

## Population frequency

Rare-disease studies often use population AF <0.001 for dominant/de novo models and <0.01 for
recessive models. Trio VCF Explorer reports available population AF from VEP but does not yet apply
it automatically, because missing/ancestry-specific population data must be handled explicitly.

## Primary references

1. Pedersen BS et al. Effective variant filtering and expected candidate variant yield in studies of
   rare human disease. *NPJ Genomic Medicine*. 2021. https://doi.org/10.1038/s41525-021-00227-3
2. Patel ZH et al. The struggle to find reliable results in exome sequencing data: filtering out
   Mendelian errors. *Frontiers in Genetics*. 2014. https://doi.org/10.3389/fgene.2014.00016
3. Kucinskas V et al. Insights Into de novo Mutation Variation in Lithuanian Exome. *Frontiers in
   Genetics*. 2018. https://doi.org/10.3389/fgene.2018.00315
4. Ensembl Variant Effect Predictor documentation. https://www.ensembl.org/info/docs/tools/vep/

