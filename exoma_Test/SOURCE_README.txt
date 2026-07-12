Both Ashkenazim Jewish (AJ) trio (HG002, HG003 and HG004) and the Chinese son (HG005) were whole exome sequenced on an Illumina HiSeq 2500 with 150bp paired-end reads. The coding exons were captured by Agilent SureSelect Human All Exon V5 kit. The sequencing data were then aligned by bwa mem against b37 human decoy reference genome. The alignments were sorted and PCR duplicates were marked by Picard. For AJ trios, a joint variant calling was performed by GATK HaplotypeCaller on all three samples. For the Chinese son, both single sample variant calling (a VCF file) and the first step in cohort analysis (a gVCF file) were performed by GATK HaplotypeCaller. All variants in VCF files were quality filtered by GATK SNP variant quality score recalibration and indel hard filtration. All BAM files, VCF/gVCF files, their index files, the list file describing the variant calling regions (target regions extended with 50 bp on each end) and  the md5sum file are provided.

BAM files and their index files:
151002_7001448_0359_AC7F6GANXX_Sample_HG002-EEogPU_v02-KIT-Av5_AGATGTAC_L008.posiSrt.markDup.bai
151002_7001448_0359_AC7F6GANXX_Sample_HG002-EEogPU_v02-KIT-Av5_AGATGTAC_L008.posiSrt.markDup.bam
151002_7001448_0359_AC7F6GANXX_Sample_HG003-EEogPU_v02-KIT-Av5_TCTTCACA_L008.posiSrt.markDup.bai
151002_7001448_0359_AC7F6GANXX_Sample_HG003-EEogPU_v02-KIT-Av5_TCTTCACA_L008.posiSrt.markDup.bam
151002_7001448_0359_AC7F6GANXX_Sample_HG004-EEogPU_v02-KIT-Av5_CCGAAGTA_L008.posiSrt.markDup.bai
151002_7001448_0359_AC7F6GANXX_Sample_HG004-EEogPU_v02-KIT-Av5_CCGAAGTA_L008.posiSrt.markDup.bam
151002_7001448_0359_AC7F6GANXX_Sample_HG005-EEogPU_v02-KIT-Av5_CGCATACA_L008.posiSrt.markDup.bai
151002_7001448_0359_AC7F6GANXX_Sample_HG005-EEogPU_v02-KIT-Av5_CGCATACA_L008.posiSrt.markDup.bam

Joint Variant Calling file for AJ trio:
HG002-HG003-HG004.jointVC.filter.vcf
HG002-HG003-HG004.jointVC.filter.vcf.idx

Single sample variant calling file for the Chinese son:
HG005.singleSampleVC.filter.vcf
HG005.singleSampleVC.filter.vcf.idx

gVCF for the Chinese son:
HG005.cohort.g.vcf
HG005.cohort.g.vcf.idx 

the list file describing the variant calling regions:
wex_Agilent_SureSelect_v05_b37.baits.slop50.merged.list

the md5sum file:
md5sum.txt
