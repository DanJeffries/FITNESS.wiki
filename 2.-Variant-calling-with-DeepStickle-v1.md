Now that we have a trained variant caller for stickleback, we will use it to call variants in the >9000 founding fish. This is pretty straightforward for most of the genome, however there are some things to consider regarding the mtDNA and sex chromosome compartments of the genome. 

# Calling variants in autosomes

This is straightforward - we will use DeepStickle on bam files aligned against the genome containing all autosomes, the mtDNA and the X chromosome. All unplaced scaffolds are kept in and the alignment is performed on the whole unmasked genome. However, as variant calling will be unreliable in repetitive regions, and as the task is already so computationally large, we will mask the genome after the alignment step. Thus examples and variant calling are only done for the unmasked portion of the genome. 

# mtDNA
The genome assembly contains an assembly of the mitochondrial genome too. There may be mitochondrial effects so it is worth tracking a handful of loci in the mitochondria that are diagnostic for different haplogroups. Variant calling here can proceed in the same way as in the autosomes, though depth will be much higher. There is a consideration the the DV model is not well trained for calling SNPs on mt genomes, but we are concerned mostly with general haplotype structure, and don't need the exhaustive level of accuracy that we are striving for in the nucleome. 

# Sex chromosomes
There are three compartments to the sex chromosomes. 1) Regions that are on both the X and Y. These positions are always diploid and so variant calling is possible in both females and males. 2) Regions that are X-specific (lost on the Y). These regions are only diploid in females, so variants cannot be called within males. 3) Regions that are Y-specific. These regions are always haploid, and only ever found in males. Variants within individuals therefore don't exist, though between males they do. Each of these compartments requires a different varaint calling approach. 

1) Diploid regions can be called along with the autosomes. These are the easiest to deal with. 
2) X-specific regions can be called with autosomes in females, but not in males. In males we can use the haploid variant calling function of DeepVariant. 
3) Y-specific regions are the most awkward. We first need to identify Y specific regions by re-aligning data to a reference genome that includes the Y chromosome, instead of the X chromosome. This will take a lot of time for the whole dataset. Comparing male and female coverage will show us which locations are Y-specific (haploid coverage in males, zero coverage in females). We would then use the haploid DV calling function again for these regions in males. 

