# Local phylogeny and haplotype network

Tree: IQ-TREE maximum likelihood on the 100 kb window
(chr6:99,865,300-99,960,000, hg38), one haplotype per modern human
individual, rooted on the chimpanzee sequence. Outputs: `samples.fasta.treefile`,
`samples.fasta.iqtree`. Visualised in FigTree.

Network: 40 individuals sampled per 1000 Genomes super-population plus
chimpanzee, Denisovan, Neanderthal and Papuan ancestral-allele carriers
(209 total). VCF converted to NEXUS with vcf2phylip; TRAITS block generated
by a local bash script; median-joining network built in PopART (epsilon = 0).

Record exact software versions here before release.
