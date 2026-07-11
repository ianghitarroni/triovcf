# Scientific decisions

- Absence in an ordinary VCF is `missing_record`, never inferred `hom_ref`. An explicit, usable gVCF
  reference block is required before treating an absent variant site as reference.
- Confidence is categorical technical evidence completeness, never pathogenicity probability.
- De novo requires explicit usable reference calls in both parents and a technically usable ALT call
  in the proband; otherwise classification is insufficient evidence.
- Male chrX outside assembly-specific PAR follows haploid maternal-transmission rules. PAR follows
  autosomal rules. Unknown proband sex produces insufficient evidence for non-PAR X interpretation.
- Compound heterozygosity retains every quality-passing maternal/paternal pair in a gene. Parental
  origin supports inferred trans but does not establish disease causality.
- Default DP/GQ/AD/AB values are adjustable technical filters and are not universal clinical criteria.
- Multiallelic validation is surfaced conservatively; robust allele-index remapping after splitting is
  required before clinical-grade interpretation and remains outside this MVP.

