# SNP-related notes

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) [![PR's Welcome](https://img.shields.io/badge/PRs-welcome-brightgreen.svg?style=flat)](http://makeapullrequest.com) 

SNP- and genome variation-related tools and genomics data analysis resources. Please [contribute and get in touch](CONTRIBUTING.md)! See [MDmisc notes](https://github.com/mdozmorov/MDmisc_notes) for other programming and genomics-related notes.

# Table of contents

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->


- [Variant calling pipelines](#variant-calling-pipelines)
  - [Preprocessing tools](#preprocessing-tools)
  - [Depth](#depth)
  - [Genome comparison](#genome-comparison)
- [SNP callers](#snp-callers)
  - [RNA-seq SNP callers](#rna-seq-snp-callers)
  - [Deep learning SNP callers](#deep-learning-snp-callers)
  - [Long-read variant callers](#long-read-variant-callers)
- [SNP annotations](#snp-annotations)
- [SNP signatures](#snp-signatures)
- [SNP pathogenicity scores](#snp-pathogenicity-scores)
- [SNP visualization, clustering](#snp-visualization-clustering)
- [SNP, GWAS databases](#snp-gwas-databases)
  - [GWAS pipelines](#gwas-pipelines)
  - [Ancestry](#ancestry)
  - [eQTLs](#eqtls)
  - [Polygenic risk score](#polygenic-risk-score)
  - [Regulatory](#regulatory)
- [InDels](#indels)
- [CNV, SV](#cnv-sv)
- [Power](#power)
- [Miscellaneous](#miscellaneous)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Variant calling pipelines

- Practical recommendations for QC and analysis of whole-genome and exome sequencing. Resources ([gnomAD](#gnomad), [Bravo variant browser](https://bravo.sph.umich.edu/)), pipelines ([RICOPILI pipeline](https://sites.google.com/a/broadinstitute.org/ricopili/)). Description of tools for conducting QC (PLINK, VCFtools, [bcftools](#samtools), [vcfexpress](https://github.com/brentp/vcfexpress), [Hail](https://hail.is/)). Filters description and recommendations for filtering (low complexity regions, LD pruning). Individual variant filters include the phred-scaled likelihood of the genotype (remove PL<20), Genotype quality (remove GQ<20), Allele balance (remove AB<0.2-0.25), changing them depending on sequencing depth. Table 2 - Hail commands for variant filtering. Sample filtering, e.g., insufficient read depth, call rate, contamination ([CHARR](https://doi.org/10.1016/j.ajhg.2023.10.011)), chimeric read rate, excessive relatedness (Hail's identity_by_descent() and similar commands), Ti/Tv ratio (expected 3-3.3 for coding and 2 for whole genome), proportions of variant types (indels are much less common). Variant Quality Score Recalibration and reapplication of the filters. Visualization of QC metrics is critical. [GitHub](https://github.com/jsealock1/sequencing_qc) repo for conducting quality filtering on variants and samples from WES in Hail. <details>
    <summary>Paper</summary>
    Sealock, Julia M., Franjo Ivankovic, Calwing Liao, Siwei Chen, Claire Churchhouse, Konrad J. Karczewski, Daniel P. Howrigan, and Benjamin M. Neale. “Tutorial: Guidelines for Quality Filtering of Whole-Exome and Whole-Genome Sequencing Data for Population-Scale Association Analyses.” Nature Protocols 20, no. 9 (September 2025): 2372–82. https://doi.org/10.1038/s41596-025-01169-1
</details>

- Introduction to genomic variant calling, panel/exome/whole genome sequencing technologies (Table 1), preprocessing, analysis (SNVs/indels, mutations, CNVs, SVs, gene fusions, Table 2), gold standard datasets (GIAB), best practices, filtering for each type of genomic variant. <details>
    <summary>Paper</summary>
    Koboldt, Daniel C. “Best Practices for Variant Calling in Clinical Sequencing.” Genome Medicine 12, no. 1 (October 2020): 91. https://doi.org/10.1186/s13073-020-00791-w
</details>

- <a name="metapipeline-dna">[Metapipeline-DNA](https://github.com/uclahs-cds/metapipeline-DNA)</a> - Nextflow pipeline for whole genome and targeted sequencing data analysis. Supports germline DNA sequencing, family trios, unpaired tumor, multi-region tumor-normal pairs. QC, alignment, recalibration, SNP/SV/CNA calling (HaplotypeCaller, MuTect2, [Strelka2](#strelka), SomaticSniper, MuSE2, [DELLY2](#delly), CNV_FASETS, Battenberg) and selecting consensus/stable variants, phylogeny, ancestry, annotation ([SnpEff](#snpeff), Funcotator, VEP, ClinVar), visualization. Gold-standard tools like GATK, Plink. Tested on the ICGC-TCGA DREAM Somatic Mutation Calling Tumor Heterogeneity Challenge data. <details>
    <summary>Paper</summary>
    Patel, Yash, Chenghao Zhu, Takafumi N. Yamaguchi, Nicholas K. Wang, Nicholas Wiltsie, Nicole Zeltser, Alfredo E. Gonzalez, et al. “Metapipeline-DNA: A Comprehensive Germline and Somatic Genomics Nextflow Pipeline.” Cell Reports Methods 6, no. 3 (March 2026): 101340. https://doi.org/10.1016/j.crmeth.2026.101340
</details>

- <a name="topmed">[TOPMed Variant Calling Pipeline](https://github.com/statgen/topmed_variant_calling)</a>. C++, Python. Runs on Google cloud. <details>
    <summary>Paper</summary>
    Taliun, Daniel, Daniel N. Harris, Michael D. Kessler, Jedidiah Carlson, Zachary A. Szpiech, Raul Torres, Sarah A. Gagliano Taliun, et al. “Sequencing of 53,831 Diverse Genomes from the NHLBI TOPMed Program.” Nature 590, no. 7845 (February 2021): 290–99. https://doi.org/10.1038/s41586-021-03205-y
</details>

- <a name="samtools">[SAMtools, BCFtools, and HTSlib](https://www.htslib.org/)</a> development history, functionality. Work directly with SAM, BAM, or CRAM formats. Improved functionality, e.g., indexing files as they are written, speed improvement. [HTSlib landing page](https://www.htslib.org/) with download, workflows, documentation, support links. [HTSlib manual pages](https://www.htslib.org/doc/#manual-pages), [SAMtools manual](https://www.htslib.org/doc/samtools.html), [BCFtools manual](https://www.htslib.org/doc/bcftools.html). [Supplementary data](http://gigadb.org/dataset/100866), Table S1: SAMtools commands; Table S2: BCFtools commands. <details>
    <summary>Paper</summary>
    Danecek, Petr, James K. Bonfield, Jennifer Liddle, John Marshall, Valeriu Ohan, Martin O. Pollard, Andrew Whitwham, et al. “Twelve Years of SAMtools and BCFtools.” GigaScience 10, no. 2 (January 2021): giab008. https://doi.org/10.1093/gigascience/giab008
</details>

- <a name="mapcaller">[MapCaller](https://github.com/hsinnan75/MapCaller)</a> - map reads and identify genomic variants, indels, inversions, translocations. Based on the KART method. Outperforms GATK, Freebayes, Mpileup. C, C++. Conda, local installation. <details>
    <summary>Paper</summary>
    Lin, Hsin-Nan, and Wen-Lian Hsu. “MapCaller – An Integrated and Efficient Tool for Short-Read Mapping and Variant Calling Using High-Throughput Sequenced Data.” Preprint, bioRxiv, September 26, 2019. https://doi.org/10.1101/783605
</details>

- <a name="dnascan">[DNAscan](https://github.com/KHP-Informatics/DNAscan)</a> - a pipeline for DNA-seq analysis to call SNPs, indels, SVs, repeat expansions and viral genetic material. Four parts - alignment (HISAT2, BWA mem), analysis (Freebayes, GATK HC, [Manta](#manta), Expansion Hunter), annotation ([Annovar](#annovar)), report generation. Python, shell. Docker, local installation. <details>
    <summary>Paper</summary>
    Iacoangeli, A., A. Al Khleifat, W. Sproviero, A. Shatunov, A. R. Jones, S. L. Morgan, A. Pittman, R. J. Dobson, S. J. Newhouse, and A. Al-Chalabi. “DNAscan: Personal Computer Compatible NGS Analysis, Annotation and Visualisation.” BMC Bioinformatics 20, no. 1 (April 2019): 213. https://doi.org/10.1186/s12859-019-2791-8
</details>

- <a name="crg2">[crg2](https://github.com/ccmbioinfo/crg2)</a> is a research pipeline aimed at discovering clinically relevant variants (SNVs, SVs) in whole genome sequencing data. Snakemake and Conda, runs on PBS. Python, shell. Conda, local installation.

### Preprocessing tools

- <a name="fixitfelix">[FixItFelix](https://github.com/srbehera/FixItFelix)</a> - realignment of reads in 1.2 Mbp duplicated and 8.04 Mbp collapsed regions in the GRCh38 assembly, affecting 33 protein-coding genes, including 12 with medical relevance. A modified GRCh38 reference that includes masked regions and new decoy contigs. Used two benchmarking datasets, improves nearly all metrics. <details>
    <summary>Paper</summary>
    Behera, Sairam, Jonathon LeFaive, Peter Orchard, Medhat Mahmoud, Luis F. Paulin, Jesse Farek, Daniela C. Soto, et al. “FixItFelix: Improving Genomic Analysis by Fixing Reference Errors.” Genome Biology 24, no. 1 (February 2023): 31. https://doi.org/10.1186/s13059-023-02863-7
</details>

- <a name="variantqc">[VariantQC](https://github.com/BimberLab/DISCVRSeq/)</a> - VCF quality control tool, part of [DISCVRseq](https://github.com/BimberLab/DISCVRSeq) toolkit. Uses GATK4 engine. Java wrapper of GATK's VariantEval tool. Input - VCF file and an indexed genome FASTA file. Output - MultiQC-templated report. Java. <details>
    <summary>Paper</summary>
    Yan, Melissa Y., Betsy Ferguson, and Benjamin N. Bimber. “VariantQC: A Visual Quality Control Report for Variant Evaluation.” Bioinformatics 35, no. 24 (December 2019): 5370–71. https://doi.org/10.1093/bioinformatics/btz560
</details>

- <a name="vcfr">[vcfR](https://cran.r-project.org/web/packages/vcfR/index.html)</a> - Manipulate and Visualize VCF Data. R. <details>
    <summary>Paper</summary>
    Knaus, Brian J., and Niklaus J. Grünwald. “vcfR: A Package to Manipulate and Visualize Variant Call Format Data in R.” Molecular Ecology Resources 17, no. 1 (January 2017): 44–53. https://doi.org/10.1111/1755-0998.12549
</details>

- <a name="bamsurgeon">[BAMsurgeon](https://github.com/adamewing/bamsurgeon)</a> - tools for adding mutations to existing .bam files, used for testing mutation callers. Python, shell. <details>
    <summary>Paper</summary>
    Ewing, Adam D., Kathleen E. Houlahan, Yin Hu, Kyle Ellrott, Cristian Caloian, Takafumi N. Yamaguchi, J. Christopher Bare, et al. “Combining Tumor Genome Simulation with Crowdsourcing to Benchmark Somatic Single-Nucleotide-Variant Detection.” Nature Methods 12, no. 7 (July 2015): 623–30. https://doi.org/10.1038/nmeth.3407
</details>

- <a name="genomics_general">[genomics_general](https://github.com/simonhmartin/genomics_general)</a> - This is a collection of scripts for a range of genomic data processing and analysis. Processing VCF files; Diversity and divergence analyses in sliding windows; Distance matrix; ABBA-BABA statistics in sliding windows; Trees for sliding windows. Python.

- <a name="allelecount">[alleleCount](https://github.com/cancerit/alleleCount)</a> - Takes a file of locations and a [cr|b]am file and generates a count of coverage of each allele [ACGT] at that location. C, Perl, shell. Docker.

- <a name="pyvcf">[PyVCF](https://pyvcf.readthedocs.io)</a> - A Variant Call Format Parser for Python. Has `vcf_melt` tool to reformat a VCF into long format. Python.

- <a name="rust-bio-tools">[Rust-bio-tools](https://github.com/rust-bio/rust-bio-tools)</a> - VCF matching, conversion to text, report, FASTQ split/filter, BAM depth, merging. Rust.

- <a name="vcf-diff">[vcf-diff](https://github.com/dfornika/vcf-diff)</a> - Check for differences between two vcf files.

- <a name="vcf-split">[vcf-split](https://github.com/auerlab/vcf-split)</a> - Split combined-sample VCF stream into single-sample VCF files. C, shell.

- <a name="vcf2tsvpy">[vcf2tsvpy](https://github.com/sigven/vcf2tsvpy)</a> - Genomic VCF to tab-separated values, by [Sigve Nakken](https://github.com/sigven). Python.

### Depth

- <a name="perbase">[perbase](https://github.com/sstadick/perbase)</a> - Per-base per-nucleotide depth analysis. Written in Rust, command line. <details>
    <summary>Paper</summary>
    Stadick, Seth. “perbase: A Performant Per-Base Sequencing Metrics Toolkit with Accurate Handling of Complex Alignments.” Journal of Open Source Software 11, no. 119 (March 2026): 9774. https://doi.org/10.21105/joss.09774
</details>

- <a name="pandepth">[PanDepth](https://github.com/HuiyangYu/PanDepth)</a> - PanDepth, an ultra-fast and efficient genomic tool for coverage calculation. <details>
    <summary>Paper</summary>
    Yu, Huiyang, Chunmei Shi, Weiming He, Feng Li, and Bo Ouyang. “PanDepth, an Ultrafast and Efficient Genomic Tool for Coverage Calculation.” Briefings in Bioinformatics 25, no. 3 (March 2024): bbae197. https://doi.org/10.1093/bib/bbae197
</details>

- <a name="bamscale">[BAMscale](https://github.com/ncbi/BAMscale)</a> - BAMscale is a one-step tool for either 1) quantifying and normalizing the coverage of peaks or 2) generated scaled BigWig files for easy visualization of commonly used DNA-seq capture based methods. C, R. <details>
    <summary>Paper</summary>
    Pongor, Lorinc S., Jacob M. Gross, Roberto Vera Alvarez, Junko Murai, Sang-Min Jang, Hongliang Zhang, Christophe Redon, et al. “BAMscale: Quantification of Next-Generation Sequencing Peaks and Generation of Scaled Coverage Tracks.” Epigenetics & Chromatin 13, no. 1 (April 2020): 21. https://doi.org/10.1186/s13072-020-00343-x
</details>

- <a name="mosdepth">[mosdepth](https://github.com/brentp/mosdepth)</a> - fast BAM/CRAM depth calculation for WGS, exome, or targeted sequencing. Nim, shell. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., and Aaron R. Quinlan. “Mosdepth: Quick Coverage Calculation for Genomes and Exomes.” Bioinformatics 34, no. 5 (March 2018): 867–68. https://doi.org/10.1093/bioinformatics/btx699
</details>

- <a name="goleft">[goleft](https://github.com/brentp/goleft)</a> - a collection of bioinformatics tools distributed under MIT license in a single static binary. covstats - estimate coverage and insert-size statistics on bams by sampling; depth - parallelize calls to [samtools](#samtools) in user-defined windows; depthwed - matricize output from depth to n-sites * n-samples; indexcov - quick coverage estimate using only the bam index; indexsplit - generate regions of even data across a cohort (for parallelization); samplename - report samplename(s) from a bam's SM tag. Go. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., Ryan L. Collins, Michael E. Talkowski, and Aaron R. Quinlan. “Indexcov: Fast Coverage Quality Control for Whole-Genome Sequencing.” GigaScience 6, no. 11 (November 2017): 1–6. https://doi.org/10.1093/gigascience/gix090
</details>

- <a name="bamcoverage">[bamCoverage](https://deeptools.readthedocs.io/en/latest/content/tools/bamCoverage.html)</a> - BAM to bigWig conversion, part of [Deeptools](https://deeptools.readthedocs.io/). Python, shell. <details>
    <summary>Paper</summary>
    Ramírez, Fidel, Devon P. Ryan, Björn Grüning, Vivek Bhardwaj, Fabian Kilpert, Andreas S. Richter, Steffen Heyne, Friederike Dündar, and Thomas Manke. “deepTools2: A Next Generation Web Server for Deep-Sequencing Data Analysis.” Nucleic Acids Research 44, no. W1 (July 2016): W160–65. https://doi.org/10.1093/nar/gkw257
</details>

- <a name="histonesig">[histoneSig](https://github.com/xtmgah/histoneSig)</a> - R package for working with genome files as continuous representations or "signals". R.

### Genome comparison

- <a name="nahrwhals">[NAHRwhals](https://github.com/WHops/NAHRwhals)</a> - R package and wrapper functions for identifying serial structural variations from genome assemblies. Dotplot visualization. <details>
    <summary>Paper</summary>
    Höps, Wolfram, Tobias Rausch, Michael Jendrusch, Hufsah Ashraf, Peter A. Audano, Ola Austine, Anna O. Basile, et al. “Impact and Characterization of Serial Structural Variations across Humans and Great Apes.” Nature Communications 15, no. 1 (September 2024): 8007. https://doi.org/10.1038/s41467-024-52027-9
</details>

- <a name="moddotplot">[ModDotPlot](https://github.com/marbl/ModDotPlot)</a> - tandem repeat visualization, alignment-free dot plot viewer, k-mer based sequence identity (MurMurHash3). Input - a list of sequences in FASTA format. Output - a self-identity heatmap for each sequence, as well as comparative heatmaps for all pairwise combinations of sequences. Static and interactive modes. Improved performance over StainedGlass. <details>
    <summary>Paper</summary>
    Sweeten, Alexander P., Michael C. Schatz, and Adam M. Phillippy. “ModDotPlot—Rapid and Interactive Visualization of Tandem Repeats.” Bioinformatics 40, no. 8 (August 2024): btae493. https://doi.org/10.1093/bioinformatics/btae493
</details>

- <a name="syntenyplotter">[syntenyPlotteR](https://github.com/marta-fb/syntenyPlotteR)</a> - R package to draw syntenic plots in 3 different styles (highway, inferCARs, linear pairwise style). <details>
    <summary>Paper</summary>
    Quigley, Sarah, Joana Damas, Denis M. Larkin, and Marta Farré. “syntenyPlotteR: A User-Friendly R Package to Visualize Genome Synteny, Ideal for Both Experienced and Novice Bioinformaticians.” Bioinformatics Advances 3, no. 1 (January 2023): vbad161. https://doi.org/10.1093/bioadv/vbad161
</details>

- <a name="syri">[SyRI](https://schneebergerlab.github.io/syri/)</a> (Synteny and Rearrangement Identifier) - whole genome/chromosome assembly comparison tool. Identifies structural and sequence differences, then local sequence differences within rearranged and non-rearranged syntenic regions. Outperforms AsmVar, Smartie-sv, Assemblytics, [Sniffles](#sniffles), Picky, [LUMPY](#lumpy), on synthetic data. Python. [GitHub](https://github.com/schneebergerlab/syri). <details>
    <summary>Paper</summary>
    Goel, Manish, Hequan Sun, Wen-Biao Jiao, and Korbinian Schneeberger. “SyRI: Finding Genomic Rearrangements and Local Sequence Differences from Whole-Genome Assemblies.” Genome Biology 20, no. 1 (December 2019): 277. https://doi.org/10.1186/s13059-019-1911-0
</details>

- <a name="ragout2">[Ragout2](https://github.com/fenderglass/Ragout)</a> - a reference-assisted assembly tool that works for large and complex genomes. Combines Cactus, a multiple whole-genome aligner, with a new iterative graph simplification algorithm that produces hierarchical synteny blocks on multiple scales. Utilizes information from multiple genomes. Infers the evolutionary relationships between the genomes and builds the final assemblies using a genome rearrangement approach. Detects synteny blocks, resolves repeats, chimeric sequences. Accuracy comparable with assemblies from BioNano maps, Hi-C, BAC clones, FISH. Benchmarked against RACA on simulated and experimental (16 mouse genomes) data. See also [maf2synteny](https://github.com/fenderglass/maf2synteny). <details>
    <summary>Paper</summary>
    Kolmogorov, Mikhail, Joel Armstrong, Brian J. Raney, Ian Streeter, Matthew Dunn, Fengtang Yang, Duncan Odom, et al. “Chromosome Assembly of Large and Complex Genomes Using Multiple References.” Genome Research 28, no. 11 (November 2018): 1720–32. https://doi.org/10.1101/gr.236273.118
</details>

- <a name="sibelia">[Sibelia](https://github.com/bioinf/Sibelia)</a> - synteny finder in multiple microbial genomes using iterative de Bruijn graphs. Represents synteny blocks in a hierarchy. Outperforms Mugsy, Multiz, Mauve on synthetic and experimental data. [Webserver](http://bioinf.spbau.ru/sibelia). <details>
    <summary>Paper</summary>
    Minkin, Ilya, Anand Patel, Mikhail Kolmogorov, Nikolay Vyahhi, and Son Pham. “Sibelia: A Scalable and Comprehensive Synteny Block Generation Tool for Closely Related Microbial Genomes.” In Algorithms in Bioinformatics, edited by Aaron Darling and Jens Stoye, 215–29. Lecture Notes in Computer Science 8126. Springer, 2013. https://doi.org/10.1007/978-3-642-40453-5_17
</details>

- <a name="lastz">[LASTZ](https://github.com/lastz/lastz)</a> - pairwise DNA sequence aligner and plotter. [Documentation](https://lastz.github.io/lastz/).

## SNP callers

- Overview of 46 somatic Single Nucleotide Variant (SNV) caller tools. Pre-processing, variant evaluation, and post-filtering steps. Four categories of algorithms, description of each, and the corresponding tools: matched tumor-normal (position-, haplotype-, machine learning-based methods, [Table 1](https://www.sciencedirect.com/science/article/pii/S2001037017300946?via%3Dihub#t0005)), single-sample ([Table 2](https://www.sciencedirect.com/science/article/pii/S2001037017300946?via%3Dihub#t0010), some offer somatic-germline classification), UMI-based (UMI technology, [Figure 1](https://www.sciencedirect.com/science/article/pii/S2001037017300946?via%3Dihub#f0005), [Table 3](https://www.sciencedirect.com/science/article/pii/S2001037017300946?via%3Dihub#t0015)), and RNA-seq (Technology, issues, [Table 4](https://www.sciencedirect.com/science/article/pii/S2001037017300946?via%3Dihub#t0020)) variant calling. Benchmarking using tools for generating synthetic reads, spike-ins, GiAB, melanoma-normal samples, performance evaluation metrics. Issues in representing complex variants and tools for variant normalization. Deep neural network-based algorithms perform best. <details>
    <summary>Paper</summary>
    Xu, Chang. “A Review of Somatic Single Nucleotide Variant Calling Algorithms for Next-Generation Sequencing Data.” Computational and Structural Biotechnology Journal 16 (January 2018): 15–24. https://doi.org/10.1016/j.csbj.2018.01.003
</details>

- <a name="unmasc">[UNMASC](https://github.com/pllittle/UNMASC)</a> - R package for tumor-only variant calling. Filter and annotate tumor-only variant calls through the integration of public database annotations (pools of unmatched normals), clustering, and segmentation (data-driven detection of hard to map regions) to provide the user with a clear characterization of each variant when called against a set of unmatched normal controls (10 sufficient). Data and database at [dbGAP](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001713.v1.p1). R, C++. <details>
    <summary>Paper</summary>
    Little, Paul, Heejoon Jo, Alan Hoyle, Angela Mazul, Xiaobei Zhao, Ashley H. Salazar, Douglas Farquhar, et al. “UNMASC: Tumor-Only Variant Calling with Unmatched Normal Controls.” NAR Cancer 3, no. 4 (October 2021): zcab040. https://doi.org/10.1093/narcan/zcab040
</details>

- <a name="varlociraptor">[Varlociraptor](https://varlociraptor.github.io)</a> - a unifying statistical model allowing for the detection of SNVs, MNVs, InDels, Inversions, Duplications, Breakends. Explicitly controls FDR. Defines variant calling grammar, allowing for defining all types of variants. Tumor-normal comparison allows for classifying variants into germline, somatic variants. Evaluated on simulated (artificial clones) and real (Venter's genome) data. Outperforms six other variant callers. Can call variants in single samples, in RNA-seq data, FFPE artifact detection. [Tweet](https://twitter.com/johanneskoester/status/1331218560367128577?s=20). [dna-seq-varlociraptor](https://github.com/snakemake-workflows/dna-seq-varlociraptor) - A Snakemake workflow for calling small and structural variants under any kind of scenario (tumor/normal, tumor/normal/relapse, germline, pedigree, populations) via the unified statistical model of Varlociraptor. Rust, Conda installation. <details>
    <summary>Paper</summary>
    Köster, Johannes, Louis J. Dijkstra, Tobias Marschall, and Alexander Schönhuth. “Varlociraptor: Enhancing Sensitivity and Controlling False Discovery Rate in Somatic Indel Discovery.” Genome Biology 21, no. 1 (April 2020): 98. https://doi.org/10.1186/s13059-020-01993-6
</details>

- <a name="samovar">[Samovar](https://github.com/cdarby/samovar)</a> - mosaic SNV calling from single samples sequenced using WGS 10X linked reads technology. Intro to mosaic SNVs, linked reads. Outperforms MuTect2, MosaicHunter. Python, shell. <details>
    <summary>Paper</summary>
    Darby, Charlotte A., James R. Fitch, Patrick J. Brennan, Benjamin J. Kelly, Natalie Bir, Vincent Magrini, Jeffrey Leonard, et al. “Samovar: Single-Sample Mosaic Single-Nucleotide Variant Calling with Linked Reads.” iScience 18 (August 2019): 1–10. https://doi.org/10.1016/j.isci.2019.05.037
</details>

- <a name="strelka">[Strelka2](https://github.com/Illumina/strelka)</a> - a fast and accurate small variant caller optimized for analysis of germline variation in small cohorts and somatic variation in tumor/normal sample pairs. Tiered haplotype model, selected according to the locus properties (Methods). Multiple improvements, speed-ups. Outperforms GATK4, FreeBayes on SNPs and indels ([PrecisionFDA](https://precision.fda.gov/), [GIAB](https://github.com/genome-in-a-bottle) datasets, in silico mixtures). C++, Python. <details>
    <summary>Paper</summary>
    Kim, Sangtae, Konrad Scheffler, Aaron L. Halpern, Mitchell A. Bekritsky, Eunho Noh, Morten Källberg, Xiaoyu Chen, et al. “Strelka2: Fast and Accurate Calling of Germline and Somatic Variants.” Nature Methods 15, no. 8 (August 2018): 591–94. https://doi.org/10.1038/s41592-018-0051-x
</details>

- <a name="hipstr">[HipSTR](https://hipstr-tool.github.io/HipSTR/)</a> - short tandem repeat caller, resolving haplotypes. Learns locus-specific PCR stutter models using an EM algorithm, other methods to obtain more robust STR genotypes. Works on Illumina data. Input - BAM files, BED coordinates of pre-defined STRs, FASTA genome. Output - VCF of the STR genotypes. Visualization of genotypes. Works for a variety of data amount/quality. Outperforms lobstr, RepeatSeq, GATK HaplotypeCaller, Platypus, freebayes, [SAMtools](#samtools). [Tutorial](https://hipstr-tool.github.io/HipSTR-tutorial/). C, C++. <details>
    <summary>Paper</summary>
    Willems, Thomas, Dina Zielinski, Jie Yuan, Assaf Gordon, Melissa Gymrek, and Yaniv Erlich. “Genome-Wide Profiling of Heritable and De Novo STR Variations.” Nature Methods 14, no. 6 (June 2017): 590–92. https://doi.org/10.1038/nmeth.4267
</details>

- <a name="deepsnv">[DeepSNV](https://bioconductor.org/packages/deepSNV/)</a> - an R package for detecting clonal and subclonal variants from deeply sequenced clonally heterogeneous cancer data. The deepSNV algorithm is used for a comparative setup with a control experiment of the same loci and uses a beta-binomial model and a likelihood ratio test to discriminate sequencing errors and subclonal SNVs. The shearwater algorithm computes a Bayes classifier based on a beta-binomial model for variant calling with multiple samples for precisely estimating model parameters - such as local error rates and dispersion - and prior knowledge, e.g. from variation databases such as COSMIC. R. <details>
    <summary>Paper</summary>
    Gerstung, Moritz, Elli Papaemmanuil, and Peter J. Campbell. “Subclonal Variant Calling with Multiple Samples and Prior Knowledge.” Bioinformatics 30, no. 9 (May 2014): 1198–204. https://doi.org/10.1093/bioinformatics/btt750
</details>

- [GATK on Biowulf](https://hpc.nih.gov/training/gatk_tutorial/) - A practical introduction to GATK 4 on Biowulf (NIH HPC), by Qi Yu and Wolfgang Resch. Optimized scripts for HPC environment, [GitHub](https://github.com/DylanLawless/gatk4_tutorial).

- <a name="tindaisy2">[TinDaisy2](https://github.com/ding-lab/TinDaisy)</a> - the somatic variant pipeline from tumor-normal WGS/exome data.

### RNA-seq SNP callers

- Comparison of seven tools for SNP detection in scRNA-seq data. [SAMtools](#samtools), [Strelka2](#strelka), FreeBayes, and CTAT are best. <details>
    <summary>Paper</summary>
    Liu, Fenglin, Yuanyuan Zhang, Lei Zhang, Ziyi Li, Qiao Fang, Ranran Gao, and Zemin Zhang. “Systematic Comparative Analysis of Single-Nucleotide Variant Detection Methods from Single-Cell RNA Sequencing Data.” Genome Biology 20, no. 1 (November 2019): 242. https://doi.org/10.1186/s13059-019-1863-4
</details>

- <a name="smartrnaseqcaller">[SmartRNASeqCaller](https://github.com/inab/SmartRNASeqCaller)</a> - a post-processing pipeline (Python, Nextflow) to reduce false positive calls from RNA-seq. Random Forest model, trained on a mix of 20 features, generic and GATK-specific, 11 selected. GIAB and Neuromics datasets, Analysis Freeze WGS variant calls used in GTEx and Allele Specific Expression analyses as gold standard. Benchmarked against GATK best practices, SNPiR. Increases precision, minimally affects sensitivity. Nextflow, Docker implementation. <details>
    <summary>Paper</summary>
    Bosio, Mattia, Alfonso Valencia, and Salvador Capella-Gutierrez. “SmartRNASeqCaller: Improving Germline Variant Calling from RNAseq.” Preprint, bioRxiv, June 27, 2019. https://doi.org/10.1101/684993
</details>

- <a name="rna-mutect">[RNA-MuTect](https://zenodo.org/record/2620062#.XPz9e29KhQI)</a> - a method to detect somatic mutations from tissue RNA - matched normal DNA samples. Applied to TCGA, GTEx data. Most mutated are sun-exposed skin, esophagus mucosa, lung. Number of mutations in RNA is 5-fold larger than in DNA, mutations depend on coverage. Only half of DNA mutations have sufficient coverage in RNA. Filtering using 1) two aligners, 2) removal of errors based on a site-specific error model, 3) removal of RNA editing sites. Java, shell. <details>
    <summary>Paper</summary>
    Yizhak, Keren, François Aguet, Jaegil Kim, Julian M. Hess, Kirsten Kübler, Jonna Grimsby, Ruslana Frazer, et al. “RNA Sequence Analysis Reveals Macroscopic Somatic Clonal Expansion across Normal Tissues.” Science 364, no. 6444 (June 2019): eaaw0726. https://doi.org/10.1126/science.aaw0726
</details>

- <a name="unceqr">[UNCeqR](https://github.com/mwilkers/unceqr)</a> - Somatic mutation prediction by RNA and DNA integration. C. <details>
    <summary>Paper</summary>
    Wilkerson, Matthew D., Christopher R. Cabanski, Wei Sun, Katherine A. Hoadley, Vonn Walter, Lisle E. Mose, Melissa A. Troester, et al. “Integrated RNA and DNA Sequencing Improves Mutation Detection in Low Purity Tumors.” Nucleic Acids Research 42, no. 13 (July 2014): e107. https://doi.org/10.1093/nar/gku489
</details>

- <a name="rdconnect_rnaseq">[RDConnect_RNASeq](https://github.com/inab/RDConnect_RNASeq)</a> - Nextflow pipeline for SNP calling from RNA-seq data.

### Deep learning SNP callers

- <a name="neusomatic">[NeuSomatic](https://github.com/bioinform/neusomatic)</a> - Convolutional neural network (9 layers) for somatic mutations calling. Reads within 7bp window around candidate SNP are extracted, realigned, summarized into matrices for tumor-normal samples, used for classifying mutation type, length, position. Tested on GIAB samples and on DREAM datasets. Comparison with other SNP callers. Python, C++. Conda. <details>
    <summary>Paper</summary>
    Sahraeian, Sayed Mohammad Ebrahim, Ruolin Liu, Bayo Lau, Karl Podesta, Marghoob Mohiyuddin, and Hugo Y. K. Lam. “Deep Convolutional Neural Networks for Accurate Somatic Mutation Detection.” Nature Communications 10, no. 1 (March 2019): 1041. https://doi.org/10.1038/s41467-019-09027-x
</details>

- <a name="deepvariant">[DeepVariant](https://github.com/google/deepvariant)</a> is an analysis pipeline that uses a deep neural network to call genetic variants from next-generation DNA sequencing data. CNN trained to detect SNPs. Inception v2 architecture. Outperforms GATK and others in FDA challenge, GIAB data. Docker/Singularity CPU and GPU versions, local and cloud compatible. [Tweet 1](https://twitter.com/acarroll_ATG/status/1194786628759216128?s=20), [Tweet 2](https://twitter.com/brent_p/status/1194792729907093505?s=20), [GitHub repo](https://github.com/google/deepvariant/). Python, C++. Docker. <details>
    <summary>Paper</summary>
    Poplin, Ryan, Pi-Chuan Chang, David Alexander, Scott Schwartz, Thomas Colthurst, Alexander Ku, Dan Newburger, et al. “A Universal SNP and Small-Indel Variant Caller Using Deep Neural Networks.” Nature Biotechnology 36, no. 10 (October 2018): 983–87. https://doi.org/10.1038/nbt.4235
</details>

### Long-read variant callers

- Long-range sequencing and software for data processing. SMRT by Pacific Bioscience, nanopore-based by Oxford Nanopore, genome partitioning and barcoding by 10X Genomics, Hi-C based, BioNano optical mapping (Table 1). Table 2 - Bioinformatics tools for de novo genome assembly, SNP/CNV etc. variant detection, phasing, RNA-seq, methylation. Text describes each tool. <details>
    <summary>Paper</summary>
    Sedlazeck, Fritz J., Hayan Lee, Charlotte A. Darby, and Michael C. Schatz. “Piercing the Dark Matter: Bioinformatics of Long-Range Sequencing and Mapping.” Nature Reviews Genetics 19, no. 6 (June 2018): 329–46. https://doi.org/10.1038/s41576-018-0003-4
</details>

- <a name="clair3">[Clair3](https://github.com/HKU-BAL/Clair3)</a> - deep learning-based variant calling for Oxford Nanopore and PacBio HiFi reads, combining pileup and full-alignment (FASTA pileup) models, SNVs, indels, and structural variants, joint SNP/indel/SV phasing and genotyping, GPU-accelerated with a CPU mode, distributed by Singularity/Docker images. Related tools in the same family - Clair3-RNA (small variants from long-read RNA-seq), Clair3-MP (multiple sequencing platforms), Clair3-Trio and Clair3-Nova (trio and de novo calling on Nanopore). <details>
    <summary>Paper</summary>
    Zheng, Zhenxian, Minggao He, Xian Yu, Junzhe Li, Lei Chen, Angel On Ki Wong, Jingcheng Zhang, Yekai Zhou, and Ruibang Luo. “Accelerated Long-Read Variant Calling with Clair3 for Whole-Genome Sequencing.” Bioinformatics 42, no. 5 (May 2026): btag181. https://doi.org/10.1093/bioinformatics/btag181
</details>

- <a name="sniffles">[Sniffles](https://github.com/fritzsedlazeck/Sniffles)</a> - structural variant calling from long reads (PacBio, Oxford Nanopore), SV genotyping and phasing, multi-sample calling in population mode (trios, cohorts) via snf files. Sniffles2 adds mosaic and population-level SV detection. Also listed under [Long-read](https://github.com/mdozmorov/RNA-seq_notes#long-read) in RNA-seq_notes. <details>
    <summary>Paper</summary>
    Smolka, Moritz, Luis F. Paulin, Christopher M. Grochowski, Dominic W. Horner, Medhat Mahmoud, Sairam Behera, Ester Kalef-Ezra, et al. “Detection of Mosaic and Population-Level Structural Variants with Sniffles2.” Nature Biotechnology 42, no. 10 (October 2024): 1571–80. https://doi.org/10.1038/s41587-023-02024-y
</details>

- <a name="pepper-margin-deepvariant">[PEPPER-Margin-DeepVariant](https://github.com/kishwarshafin/pepper)</a> - haplotype-aware variant calling for long reads. PEPPER runs deep neural networks on local haplotypes assembled from Nanopore reads, the Margin caller identifies variants jointly present on the same haplotype, and PEPPER-Margin-DeepVariant combines this with [DeepVariant](#deepvariant) for pedigree-aware, trio-based joint calling of short-read (Illumina) and long-read data. VCF output, GPU support. <details>
    <summary>Paper</summary>
    Shafin, Kishwar, Trevor Pesout, Pi-Chuan Chang, Maria Nattestad, Alexey Kolesnikov, Sidharth Goel, Gunjan Baid, et al. “Haplotype-Aware Variant Calling with PEPPER-Margin-DeepVariant Enables High Accuracy in Nanopore Long-Reads.” Nature Methods 18, no. 11 (November 2021): 1322–32. https://doi.org/10.1038/s41592-021-01299-w
</details>

## SNP annotations

- <a name="forgedb">[FORGEdb](https://forgedb.cancer.gov/)</a> - web and standalone tool for genomic variant prioritization. Integrates multiple databases, identifies regulatory elements (ENCODE, Roadmap, etc.), TFBSs, target genes (enhancer-promoter loops, [Activity-by-contact (ABC)](#abc), etc.) for over 37M variants. A combined score of 5 lines of evidence (DNAse, Histone mark, TF motif, ABC, eQTL) that correlate with expression-modulating variants. [API](https://forgedb.cancer.gov/api-access), [LDlinkR](https://CRAN.R-project.org/package=LDlinkR) R package for programmatic access. [GitHub](https://github.com/CBIIT/nci-webtools-dceg-forgedb). <details>
    <summary>Paper</summary>
    Breeze, Charles E., Eric Haugen, María Gutierrez-Arcelus, Xiaozheng Yao, Andrew Teschendorff, Stephan Beck, Ian Dunham, et al. “FORGEdb: A Tool for Identifying Candidate Functional Variants and Uncovering Target Genes and Mechanisms for Complex Diseases.” Genome Biology 25, no. 1 (January 2024): 3. https://doi.org/10.1186/s13059-023-03126-1
</details>

- <a name="regtools">[RegTools](https://regtools.readthedocs.io/en/latest/)</a> - tools to integrate somatic variants from genomic data with splice junctions from bulk or single cell transcriptomic data to identify cis-acting variants that may cause aberrant splicing. Three sub-modules: a _variants_ module to annotate genomic variant calls for their potential splicing relevance, a _junctions_ module to analyze aligned RNA-seq data to extract and annotate splice junctions, and a _cis-splice-effects_ module that associates these variants and junctions to identify potential splice-associated variants. Compared with SpliceAI, MiSplice, Veridical, SAVNet. Applied to over 9,000 tumor samples (TCGA, MGI), used the 10 experimentally validated splice-site-creating variants from Jayasinghe et al. Input - BAM, GTF, VCF, configurable splice-region window definition. C++ implementation, [GitHub](https://github.com/griffithlab/regtools/), [Docker](https://hub.docker.com/r/griffithlab/regtools/). <details>
    <summary>Paper</summary>
    Cotto, Kelsy C., Yang-Yang Feng, Avinash Ramu, Megan Richters, Sharon L. Freshour, Zachary L. Skidmore, Huiming Xia, et al. “Integrated Analysis of Genomic and Transcriptomic Data for the Discovery of Splice-Associated Variants in Cancer.” Nature Communications 14, no. 1 (March 2023): 1589. https://doi.org/10.1038/s41467-023-37266-6
</details>

- <a name="echtvar">[echtvar](https://github.com/brentp/echtvar)</a> - fast simultaneous annotation and filtering genetic variants using 32-bit integer encoding of population variants and annotation fields ([gnomAD](#gnomad), CADD) into a compressed archive. Input: VCF/BCF files, chromosome, and a JSON5 configuration. Faster/more efficient than [slivar](#slivar), [vcfanno](#vcfanno), [bcftools](#samtools), snpSift. Examples of filtering somatic variants with dbNSFP, whole genome recessive germline variants and somatic variants. Rust. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., and Jeroen de Ridder. “Echtvar: Compressed Variant Representation for Rapid Annotation and Filtering of SNPs and Indels.” Nucleic Acids Research 51, no. 1 (January 2023): e3. https://doi.org/10.1093/nar/gkac931
</details>

- <a name="civic">[CIViC](https://civicdb.org/welcome)</a> - Clinical Interpretation of Variants in Cancer database, community curated resource. [Data releases](https://civicdb.org/releases/main). Supports variant interpretation guidelines, interfaces with other databases. [CIViCmine](http://bionlp.bcgsc.ca/civicmine/) - Text mined biomarkers in cancer for curation into the CIViC database. [Documentation](https://civic.readthedocs.io/en/latest/model/variants/name.html), [API](https://griffithlab.github.io/civic-v2/), [Youtube](https://www.youtube.com/channel/UCtZ14M7ZNmMDivSJzaHO8BQ), [GitHub](https://github.com/griffithlab/civic-v2). <details>
    <summary>Paper</summary>
    Krysiak, Kilannin, Arpad M. Danos, Jason Saliba, Joshua F. McMichael, Adam C. Coffman, Susanna Kiwala, Erica K. Barnell, et al. “CIViCdb 2022: Evolution of an Open-Access Cancer Variant Interpretation Knowledgebase.” Nucleic Acids Research 51, no. D1 (January 2023): D1230–41. https://doi.org/10.1093/nar/gkac979
</details>

- <a name="pori">[PORI](https://bcgsc.github.io/pori/)</a> (Platform for Oncogenomic Reporting and Interpretation) - analytical framework for reporting and interpreting somatic variants in cancer, prioritizes therapeutically informative alterations. Two components - GraphKB (a curated (resolving aliases, generalisms, etc., into controlled vocabulary) graph-based knowledge base integrating multiple [data sources](https://bcgsc.github.io/pori/graphkb/loading_data/#popular-resources), [API](https://github.com/bcgsc/pori_graphkb_api), [web](https://github.com/bcgsc/pori_graphkb_client), [Python](https://github.com/bcgsc/pori_graphkb_python)) and [IPR](https://github.com/bcgsc/pori_ipr_client) (Integrated Pipeline Reports, [API](https://github.com/bcgsc/pori_ipr_api), [web](https://github.com/bcgsc/pori_ipr_client), [Python](https://github.com/bcgsc/pori_ipr_python)). Flexible input variant call formats, patient data. [Demo](https://bcgsc.github.io/pori/demo/). <details>
    <summary>Paper</summary>
    Reisle, Caralyn, Laura M. Williamson, Erin Pleasance, Anna Davies, Brayden Pellegrini, Dustin W. Bleile, Karen L. Mungall, et al. “A Platform for Oncogenomic Reporting and Interpretation.” Nature Communications 13, no. 1 (February 2022): 756. https://doi.org/10.1038/s41467-022-28348-y
</details>

- <a name="slivar">[slivar](https://github.com/brentp/slivar)</a> - variant expressions, annotation, and filtering, by Brent Pedersen. expr - filter and/or annotate with INFO, trio, sample, group expressions; make-gnotate - make a compressed zip file of annotations for use by slivar; compound-hets - true compound hets using phase-by-inheritance within gene annotations. Nim, binary. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., Joe M. Brown, Harriet Dashnow, Amelia D. Wallace, Matt Velinder, Martin Tristani-Firouzi, Joshua D. Schiffman, et al. “Effective Variant Filtering and Expected Candidate Variant Yield in Studies of Rare Human Disease.” npj Genomic Medicine 6, no. 1 (July 2021): 60. https://doi.org/10.1038/s41525-021-00227-3
</details>

- <a name="varadb">[VARAdb](http://www.licpathway.net/VARAdb)</a> - a comprehensive human variation annotation database, focus on noncoding regulatory variants. A total of 577,283,813 variations, five annotation sections including ‘Variation information’, ‘Regulatory information’, ‘Related genes’, ‘Chromatin accessibility’ and ‘Chromatin interaction’. The information section includes motif changes, risk SNPs, LD SNPs, eQTLs, clinical variant-drug-gene pairs, sequence conservation, somatic mutations, enhancers, super enhancers, promoters, TFs, ChromHMM states, histone modifications, ATAC accessible regions and chromatin interactions from Hi-C and ChIA-PET. Two types of variation-related genes: 1) variation located in an enhancer may be associated with enhancer target genes predicted by the Lasso method; 2) variation-related genes based on distance. Can prioritize variations based on score, annotate novel variants and perform downstream pathway analysis. VCF annotation, one section at a time. Chromosome-specific [downloads](http://www.licpathway.net/VARAdb/download.php). <details>
    <summary>Paper</summary>
    Pan, Qi, Yue-Juan Liu, Xue-Feng Bai, Xiao-Le Han, Yong Jiang, Bo Ai, Shan-Shan Shi, et al. “VARAdb: A Comprehensive Variation Annotation Database for Human.” Nucleic Acids Research 49, no. D1 (January 2021): D1431–44. https://doi.org/10.1093/nar/gkaa922
</details>

- <a name="vicc">[The Variant Interpretation for Cancer Consortium Meta-Knowledgebase](https://search.cancervariants.org/)</a>. Aggregate interpretations covering 3,437 unique variants in 415 genes, 357 diseases, and 791 drugs. Validation using GENIE database. <details>
    <summary>Paper</summary>
    Wagner, Alex H., Brian Walsh, Georgia Mayfield, David Tamborero, Dmitriy Sonkin, Kilannin Krysiak, Jordi Deu-Pons, et al. “A Harmonized Meta-Knowledgebase of Clinical Interpretations of Somatic Genomic Variants in Cancer.” Nature Genetics 52, no. 4 (April 2020): 448–57. https://doi.org/10.1038/s41588-020-0603-8
</details>

- <a name="opencravat">[OpenCRAVAT](https://opencravat.org/)</a> - Open Custom Ranked Analysis of Variants Toolkit, extension of the Cancer-Related Analysis of Variants Toolkit (CRAVAT). Command-line and GUI interface, extensive resource catalog. Input: VCF, annotated VCF, basic tabular file format, dbSNP identifiers, 23andMe, and Ancestry.com. Output: viewer with 4 tabs: Summary, Variant, Gene, and Filter. Python. <details>
    <summary>Paper</summary>
    Pagel, Kymberleigh A., Rick Kim, Kyle Moad, Ben Busby, Lily Zheng, Collin Tokheim, Michael Ryan, and Rachel Karchin. “Integrated Informatics Analysis of Cancer-Related Variants.” JCO Clinical Cancer Informatics 4 (March 2020): 310–17. https://doi.org/10.1200/cci.19.00132
</details>

- <a name="vcf-plotein">[VCF-plotein](https://vcfplotein.liigh.unam.mx/#/)</a> - graphical, interactive interpretation of exome sequencing data in VCF format. Includes major databases, from [gnomAD](#gnomad), COSMIC to Human Phenotype Ontology and GO terms. [Shiny app](https://vcfplotein.liigh.unam.mx/#/), [GitHub](https://github.com/raulossio/VCF-plotein). <details>
    <summary>Paper</summary>
    Ossio, Raul, O. Isaac Garcia-Salinas, Diego Said Anaya-Mancilla, Jair S. Garcia-Sotelo, Luis A. Aguilar, David J. Adams, and Carla Daniela Robles-Espinoza. “VCF/Plotein: Visualization and Prioritization of Genomic Variants from Human Exome Sequencing Projects.” Bioinformatics 35, no. 22 (November 2019): 4803–5. https://doi.org/10.1093/bioinformatics/btz458
</details>

- <a name="fuma">[FUMA](https://fuma.ctglab.nl/)</a> - Functional Mapping and Annotation of GWAS using 43 scRNA-seq datasets (human and mouse). MAGMA Cell type-specific enrichment. Applied to 26 GWAS disorders. [Download](https://github.com/Kyoko-wtnb/FUMA_scRNA_data) processed data. <details>
    <summary>Paper</summary>
    Watanabe, Kyoko, Maša Umićević Mirkov, Christiaan A. de Leeuw, Martijn P. van den Heuvel, and Danielle Posthuma. “Genetic Mapping of Cell Type Specificity for Complex Traits.” Nature Communications 10, no. 1 (July 2019): 3222. https://doi.org/10.1038/s41467-019-11181-1
</details>

- <a name="conshmm">[ConsHMM](https://github.com/ernstlab/ConsHMM)</a> - genome segmentation into 100 conservation states based on a 100 species DNA sequence alignment. Hidden Markov Model, extension of ChromHMM. Compared with 12 other scores (CADD, CDTS, DANN, Eigen, Eigen-PC, FATHMM-XF, FIRE, fitCons, GERP++, PhastCons, PhyloP, REMM, also LINSIGHT, FunSeq2). Clustering, GO enrichment reveals distinct functionality. hg19 single nucleotide scores. [Download](https://figshare.com/articles/ConsHMM_100-state_Segmentation_of_hg19_Human_Genome/8162036/1). Java, Python. Conda. <details>
    <summary>Paper</summary>
    Arneson, Adriana, and Jason Ernst. “Systematic Discovery of Conservation States for Single-Nucleotide Annotation of the Human Genome.” Communications Biology 2, no. 1 (July 2019): 248. https://doi.org/10.1038/s42003-019-0488-1
</details>

- <a name="pcgr">[The Personal Cancer Genome Reporter (PCGR)](https://github.com/sigven/pcgr)</a> is a stand-alone software package for functional annotation and translation of individual cancer genomes for precision cancer medicine. Currently, it interprets both somatic SNVs/InDels and copy number aberrations. The software extends basic gene and variant annotations from the [Ensembl’s Variant Effect Predictor (VEP)](http://www.ensembl.org/info/docs/tools/vep/index.html) with oncology-relevant, up-to-date annotations retrieved flexibly through [vcfanno](#vcfanno), and produces interactive HTML reports intended for clinical interpretation. NOTE: If you also want to interrogate the clinical impact of germline variants in the same individual, try the accompanying tool [Cancer Predisposition Sequencing Reporter (CPSR)](https://github.com/sigven/cpsr). R, Python. <details>
    <summary>Paper</summary>
    Nakken, Sigve, Ghislain Fournous, Daniel Vodák, Lars Birger Aasheim, Ola Myklebost, and Eivind Hovig. “Personal Cancer Genome Reporter: Variant Interpretation Report for Precision Oncology.” Bioinformatics 34, no. 10 (May 2018): 1778–80. https://doi.org/10.1093/bioinformatics/btx817
</details>

- <a name="cancer-genome-interpreter">[Cancer Genome Interpreter](https://www.cancergenomeinterpreter.org/)</a> - annotation and interpretation of cancer genome variants. A compiled [Catalog of Cancer Genes](https://www.cancergenomeinterpreter.org/genes) involved in the onset and progression of different types of cancer, obtained via different methods and from different sources. 837 genes with evidence of a tumorigenic role in 193 different cancer types. [Catalog of Validated Oncogenic Mutations](https://www.cancergenomeinterpreter.org/mutations) - protein-affecting mutations (PAMs) that occur in genes of the Catalog of Cancer Genes. The [Cancer Biomarkers database](https://www.cancergenomeinterpreter.org/biomarkers), an expanded collection of genomic biomarkers of anti-cancer drug response on 1624 genomic biomarkers of response (sensitivity, resistance, or toxicity) to 310 drugs across 130 types of cancer. The [Cancer Bioactivities database](https://www.cancergenomeinterpreter.org/bioactivities) of 20,243 chemical compound–protein product interactions that may support novel research applications. <details>
    <summary>Paper</summary>
    Tamborero, David, Carlota Rubio-Perez, Jordi Deu-Pons, Michael P. Schroeder, Ana Vivancos, Ana Rovira, Ignasi Tusquets, et al. “Cancer Genome Interpreter Annotates the Biological and Clinical Relevance of Tumor Alterations.” Genome Medicine 10, no. 1 (March 2018): 25. https://doi.org/10.1186/s13073-018-0531-8
</details>

- <a name="clinvar">[clinvar](https://github.com/macarthur-lab/clinvar)</a> - tools to convert ClinVar data into a tab-delimited flat file; also provides the resulting file. <details>
    <summary>Paper</summary>
    Zhang, Xiaolei, Eric V. Minikel, Anne H. O’Donnell-Luria, Daniel G. MacArthur, James S. Ware, and Ben Weisburd. “ClinVar Data Parsing.” Wellcome Open Research 2 (May 2017): 33. https://doi.org/10.12688/wellcomeopenres.11640.1
</details>

- <a name="docm">[DoCM](http://www.docm.info)</a> - database of manually curated cancer SNPs from 876 publications and databases. [API](http://www.docm.info/api) to get the data, [downloads](http://www.docm.info/downloads) in other formats. <details>
    <summary>Paper</summary>
    Ainscough, Benjamin J., Malachi Griffith, Adam C. Coffman, Alex H. Wagner, Jason Kunisaki, Mayank NK Choudhary, Joshua F. McMichael, et al. “DoCM: A Database of Curated Mutations in Cancer.” Nature Methods 13, no. 10 (October 2016): 806–7. https://doi.org/10.1038/nmeth.4000
</details>

- <a name="vcfanno">[vcfanno](https://github.com/brentp/vcfanno)</a> - annotate a VCF with other VCFs/BEDs/tabixed files. Go, Python, binary. <details>
    <summary>Paper</summary>
    Pedersen, Brent S., Ryan M. Layer, and Aaron R. Quinlan. “Vcfanno: Fast, Flexible Annotation of Genetic Variants.” Genome Biology 17, no. 1 (June 2016): 118. https://doi.org/10.1186/s13059-016-0973-5
</details>

- <a name="oncotator">[ONCOTATOR](https://github.com/broadinstitute/oncotator)</a> - Cancer-oriented annotation of SNPs. 14 data sources. Goal - to identify somatic SNPs, eliminate germline. <details>
    <summary>Paper</summary>
    Ramos, Alex H., Lee Lichtenstein, Manaswi Gupta, Michael S. Lawrence, Trevor J. Pugh, Gordon Saksena, Matthew Meyerson, and Gad Getz. “Oncotator: Cancer Variant Annotation Tool.” Human Mutation 36, no. 4 (April 2015): E2423–29. https://doi.org/10.1002/humu.22771
</details>

- <a name="snpeff">[snpEff](https://pcingola.github.io/SnpEff/)</a> - a variant annotation and effect prediction tool. <details>
    <summary>Paper</summary>
    Cingolani, Pablo, Adrian Platts, Le Lily Wang, Melissa Coon, Tung Nguyen, Luan Wang, Susan J. Land, Xiangyi Lu, and Douglas M. Ruden. “A Program for Annotating and Predicting the Effects of Single Nucleotide Polymorphisms, SnpEff.” Fly 6, no. 2 (April 2012): 80–92. https://doi.org/10.4161/fly.19695
</details>

- <a name="annovar">[ANNOVAR](https://annovar.openbioinformatics.org/en/latest/user-guide/download/)</a> - functional annotation of genetic variants (hg18, hg19, hg38, mouse, worm, fly, yeast, etc.). Gene-based, region-based, filter-based annotations. [wANNOVAR](http://wannovar.wglab.org/) - web interface. <details>
    <summary>Paper</summary>
    Wang, Kai, Mingyao Li, and Hakon Hakonarson. “ANNOVAR: Functional Annotation of Genetic Variants from High-Throughput Sequencing Data.” Nucleic Acids Research 38, no. 16 (September 2010): e164. https://doi.org/10.1093/nar/gkq603
</details>

- <a name="seattleseq">[Seattle](https://snp.gs.washington.edu/SeattleSeqAnnotation154/)</a> - The SeattleSeq Annotation server provides annotation of SNVs (single-nucleotide variations) and small indels, both known and novel. This annotation includes dbSNP rs IDs, gene names and accession numbers, variation functions (e.g. missense), protein positions and amino-acid changes, conservation scores, HapMap frequencies, PolyPhen predictions, and clinical associations. <details>
    <summary>Paper</summary>
    Ng, Sarah B., Emily H. Turner, Peggy D. Robertson, Steven D. Flygare, Abigail W. Bigham, Choli Lee, Tristan Shaffer, et al. “Targeted Capture and Massively Parallel Sequencing of 12 Human Exomes.” Nature 461, no. 7261 (September 2009): 272–76. https://doi.org/10.1038/nature08250
</details>

- [awesome-cancer-variant-databases](https://github.com/seandavi/awesome-cancer-variant-databases) - A community-maintained repository of cancer clinical knowledge bases and databases focused on cancer and normal variants, by Sean Davis.

- Various genome annotations, [Source: ConsHMM Data availability section](https://www.nature.com/articles/s42003-019-0488-1#data-availability): [25-state chromatin state annotations](http://compbio.mit.edu/roadmap); [CADD score v1.0](http://krishna.gs.washington.edu/download/CADD/v1.0/whole_genome_SNVs.tsv.gz); [CADD score v1.4](http://krishna.gs.washington.edu/download/CADD/v1.4/GRCh37/whole_genome_SNVs.tsv.gz); [CDTS score](http://www.hli-opendata.com/noncoding/coord_CDTS_percentile_N7794unrelated.txt.gz), [another link](http://www.hli-opendata.com/noncoding/SNVusedForCDTScomputation_N7794unrelated_allelicFrequency0.001truncated.txt.gz); [CNEEs](http://www.stanford.edu/~lowec/data/threePeriods/hg19cnee.bed.gz); [DANN score](https://cbcl.ics.uci.edu/public_data/DANN/data/); [EIGEN and Eigen-PC score](https://xioniti01.u.hpc.mssm.edu/v1.1/); [ENCODE DHS](http://hgdownload.cse.ucsc.edu/goldenPath/hg19/encodeDCC/wgEncodeUwDnase/); [FATHMM-XF score](http://fathmm.biocompute.org.uk/fathmm-xf/); [FIRE score](https://sites.google.com/site/fireregulatoryvariation/); [fitCons score](http://compgen.cshl.edu/fitCons/0downloads/tracks/i6/scores/); [FunSeq2 score](http://org.gersteinlab.funseq.s3-website-us-east-1.amazonaws.com/funseq2.1.2/hg19_NCscore_funseq216.tsv.bgz); [GENCODE v19](https://www.gencodegenes.org/human/release_19.html); [GERP++ scores and constrained element calls](http://mendel.stanford.edu/SidowLab/downloads/gerp/); [GWAS catalog variants](https://www.ebi.ac.uk/gwas/); [LINSIGHT score](http://compgen.cshl.edu/~yihuang/tracks/LINSIGHT.bw); [Motif instances and background](http://compbio.mit.edu/encode-motifs/); [REMM score](https://zenodo.org/record/1197579/files/ReMM.v0.3.1.tsv.gz); [Roadmap Epigenomics DHS](http://egg2.wustl.edu/roadmap/data/byFileType/peaks/consolidated/narrowPeak/); [SiPhy-omega and SiPhy-pi constrained element calls (hg19 liftOver)](https://www.broadinstitute.org/mammals-models/29-mammals-project-supplementary-info).

- <a name="vatools">[VAtools](https://github.com/griffithlab/VAtools)</a> - A set of tools to annotate VCF files with expression and readcount data. Python. [vatools.org](https://vatools.readthedocs.io) - documentation.

## SNP signatures

- <a name="sigprofilerassignment">[SigProfilerAssignment](https://github.com/AlexandrovLab/SigProfilerAssignment)</a> - Assignment of known mutational signatures to individual samples and individual somatic mutations, Python. <details>
    <summary>Paper</summary>
    Díaz-Gay, Marcos, Raviteja Vangara, Mark Barnes, Xi Wang, S. M. Ashiqul Islam, Ian Vermes, Stephen Duke, et al. “Assigning Mutational Signatures to Individual Samples and Individual Somatic Mutations with SigProfilerAssignment.” Bioinformatics 39, no. 12 (December 2023): btad756. https://doi.org/10.1093/bioinformatics/btad756
</details>

- <a name="mutationalpatterns">[MutationalPatterns](https://bioconductor.org/packages/MutationalPatterns/)</a> - R package to evaluate and visualize a multitude of mutational patterns in base substitution catalogues of e.g. healthy samples, tumour samples, or DNA-repair deficient cells. The package covers a wide range of patterns including: mutational signatures, transcriptional and replicative strand bias, lesion segregation, genomic distribution and association with genomic features, which are collectively meaningful for studying the activity of mutational processes. The package works with single nucleotide variants (SNVs), insertions and deletions (Indels), double base substitutions (DBSs) and larger multi base substitutions (MBSs). R. <details>
    <summary>Paper</summary>
    Manders, Freek, Arianne M. Brandsma, Jurrian de Kanter, Mark Verheul, Rurika Oka, Markus J. van Roosmalen, Bastiaan van der Roest, Arne van Hoeck, Edwin Cuppen, and Ruben van Boxtel. “MutationalPatterns: The One Stop Shop for the Analysis of Mutational Processes.” BMC Genomics 23, no. 1 (February 2022): 134. https://doi.org/10.1186/s12864-022-08357-3
</details>

- <a name="sparsesignatures">[SparseSignatures](https://github.com/danro9685/SparseSignatures)</a>, [R package](https://bioconductor.org/packages/release/bioc/html/SparseSignatures.html) - De Novo Mutational Signature Discovery in Tumor Genomes using SparseSignatures. <details>
    <summary>Paper</summary>
    Lal, Avantika, Keli Liu, Robert Tibshirani, Arend Sidow, and Daniele Ramazzotti. “De Novo Mutational Signature Discovery in Tumor Genomes Using SparseSignatures.” PLOS Computational Biology 17, no. 6 (June 2021): e1009119. https://doi.org/10.1371/journal.pcbi.1009119
</details>

- <a name="sigminer">[sigminer](https://shixiangwang.github.io/sigminer-doc/)</a> - Genomic Alteration Signature Analysis, by Shixiang Wang, novel and known signature extraction, visualization. [GitHub](https://github.com/ShixiangWang/sigminer). R. [sigminer.prediction](https://github.com/ShixiangWang/sigminer.prediction) - Train and Predict Cancer Subtype with Keras Model based on Mutational Signatures. <details>
    <summary>Paper</summary>
    Wang, Shixiang, Huimin Li, Minfang Song, Ziyu Tao, Tao Wu, Zaoke He, Xiangyu Zhao, Kai Wu, and Xue-Song Liu. “Copy Number Signature Analysis Tool and Its Application in Prostate Cancer Reveals Distinct Mutational Processes and Clinical Outcomes.” PLOS Genetics 17, no. 5 (May 2021): e1009557. https://doi.org/10.1371/journal.pgen.1009557
</details>

- <a name="yapsa">[YAPSA](https://bioconductor.org/packages/YAPSA/)</a> - Yet Another Package for Signature Analysis, R package. Functionality used in [L. Alexandrov et al., Nature 2013](https://doi.org/10.1038/nature12477). <details>
    <summary>Paper</summary>
    Hübschmann, Daniel, Lea Jopp-Saile, Carolin Andresen, Stephen Krämer, Zuguang Gu, Christoph E. Heilig, Simon Kreutzfeldt, et al. “Analysis of Mutational Signatures with Yet Another Package for Signature Analysis.” Genes, Chromosomes and Cancer 60, no. 5 (May 2021): 314–31. https://doi.org/10.1002/gcc.22918
</details>

- <a name="signatureanalyzer">[SignatureAnalyzer](https://software.broadinstitute.org/cancer/cga/msp)</a> - finding mutation patterns in multiple samples, NMF. Part of [CGA](https://software.broadinstitute.org/cancer/cga/) Cancer Genome Analysis tools. <details>
    <summary>Paper</summary>
    Kim, Jaegil, Kent W. Mouw, Paz Polak, Lior Z. Braunstein, Atanas Kamburov, Grace Tiao, David J. Kwiatkowski, et al. “Somatic ERCC2 Mutations Are Associated with a Distinct Genomic Signature in Urothelial Tumors.” Nature Genetics 48, no. 6 (June 2016): 600–606. https://doi.org/10.1038/ng.3557
</details>

- <a name="deconstructsigs">[deconstructSigs](https://github.com/raerose01/deconstructSigs)</a> - deconstructSigs aims to determine the contribution of known mutational processes to a tumor sample. By using deconstructSigs, one can: Determine the weights of each mutational signature contributing to an individual tumor sample; Plot the reconstructed mutational profile (using the calculated weights) and compare to the original input sample. Data from Alexandrov, COSMIC, others. R implementation. <details>
    <summary>Paper</summary>
    Rosenthal, Rachel, Nicholas McGranahan, Javier Herrero, Barry S. Taylor, and Charles Swanton. “deconstructSigs: Delineating Mutational Processes in Single Tumors Distinguishes DNA Repair Deficiencies and Patterns of Carcinoma Evolution.” Genome Biology 17, no. 1 (February 2016): 31. https://doi.org/10.1186/s13059-016-0893-4
</details>

## SNP pathogenicity scores

- <a name="regbase">[regBase](https://github.com/mulinlab/regBase)</a> - Prediction of regulatory impact of variants outside of protein-coding regions, human. Trained on prediction scores from 23 tools, Gradient Tree Boosting, thorough training and evaluation. hg19 predictions are available for download. Python. <details>
    <summary>Paper</summary>
    Zhang, Shijie, Yukun He, Huanhuan Liu, Haoyu Zhai, Dandan Huang, Xianfu Yi, Xiaobao Dong, et al. “regBase: Whole Genome Base-Wise Aggregation and Functional Prediction for Human Non-Coding Regulatory Variants.” Nucleic Acids Research 47, no. 21 (December 2019): e134. https://doi.org/10.1093/nar/gkz774
</details>

- <a name="clinpred">[ClinPred](https://sites.google.com/site/clinpred/home)</a> - pathogenicity prediction for all nonsynonymous SNPs. Trained on ClinVar, validated on nine other databases. Random forest and gradient boosted decision tree, comparison with other machine learning algorithms. Downloadable scores for all nonsynonymous SNPs. <details>
    <summary>Paper</summary>
    Alirezaie, Najmeh, Kristin D. Kernohan, Taila Hartley, Jacek Majewski, and Toby Dylan Hocking. “ClinPred: Prediction Tool to Identify Disease-Relevant Nonsynonymous Single-Nucleotide Variants.” The American Journal of Human Genetics 103, no. 4 (October 2018): 474–83. https://doi.org/10.1016/j.ajhg.2018.08.005
</details>

## SNP visualization, clustering

- <a name="gw">[gw](https://github.com/kcleal/gw)</a> - A fast browser and annotation tool for genomic sequencing data. <details>
    <summary>Paper</summary>
    Cleal, Kez, Alexander Kearsey, and Duncan M. Baird. “GW: Ultra-Fast Chromosome-Scale Visualization of Genomics Data.” Nature Methods 22, no. 7 (July 2025): 1390–92. https://doi.org/10.1038/s41592-025-02749-5
</details>

- <a name="cmplot">[CMplot](https://github.com/YinLiLin/CMplot)</a> - circular and regular (horizontal) Manhattan Plots, chromosome density plots, highly customizable. <details>
    <summary>Paper</summary>
    Yin, Lilin, Haohao Zhang, Zhenshuang Tang, Jingya Xu, Dong Yin, Zhiwu Zhang, Xiaohui Yuan, et al. “rMVP: A Memory-Efficient, Visualization-Enhanced, and Parallel-Accelerated Tool for Genome-Wide Association Study.” Genomics, Proteomics & Bioinformatics 19, no. 4 (August 2021): 619–28. https://doi.org/10.1016/j.gpb.2020.10.007
</details>

- <a name="conquer">[CONQUER](https://github.com/roderickslieker/CONQUER)</a> - an R package for visualizing individual and multiple SNPs in epigenomic context, omics expression values, analysis of QTL genes for pathway enrichment. Interactive D3 graphics, circos plots. Similar functionality - [DEPICT](https://data.broadinstitute.org/mpg/depict/index.html). Input - rsIDs. <details>
    <summary>Paper</summary>
    Bouland, Gerard A., Joline W. J. Beulens, Joey Nap, Arno R. van der Slik, Arnaud Zaldumbide, Leen M. ’t Hart, and Roderick C. Slieker. “CONQUER: An Interactive Toolbox to Understand Functional Consequences of GWAS Hits.” NAR Genomics and Bioinformatics 2, no. 4 (October 2020): lqaa085. https://doi.org/10.1093/nargab/lqaa085
</details>

- <a name="gpart">[gpart](https://bioconductor.org/packages/gpart/)</a> - R package for defining LD blocks (Big-LD algorithm), and visualizing them. <details>
    <summary>Paper</summary>
    Kim, Sun Ah, Myriam Brossard, Delnaz Roshandel, Andrew D. Paterson, Shelley B. Bull, and Yun Joo Yoo. “gpart: Human Genome Partitioning and Visualization of High-Density SNP Data by Identifying Haplotype Blocks.” Bioinformatics 35, no. 21 (November 2019): 4419–21. https://doi.org/10.1093/bioinformatics/btz308
</details>

- <a name="viva">[VIVA](https://github.com/compbiocore/VariantVisualization.jl)</a> - VCF visualization tool, written in Julia. Competing tools - [vcfR](#vcfr), IGVZ, Genome Browser, Genome Savant, svviz, jvarkit - JfxNgs. Input - VCF file and, optionally, variant list, sample list, sample metadata. Filtering. Heatmap visualization. Julia. <details>
    <summary>Paper</summary>
    Tollefson, George A., Jessica Schuster, Fernando Gelin, Ashok Ragavendran, Isabel Restrepo, Paul Stey, James Padbury, and Alper Uzun. “VIVA (VIsualization of VAriants): A VCF File Visualization Tool.” Scientific Reports 9, no. 1 (September 2019): 12648. https://doi.org/10.1038/s41598-019-49114-z
</details>

- <a name="varclust">[VarClust](https://github.com/fasterius/VarClust)</a> - A Python package for clustering of single nucleotide variants from high-throughput sequencing data. Works on single-sample VCF files. <details>
    <summary>Paper</summary>
    Fasterius, Erik, Mathias Uhlén, and Cristina Al-Khalili Szigyarto. “Single-Cell RNA-Seq Variant Analysis for Exploration of Genetic Heterogeneity in Cancer.” Scientific Reports 9, no. 1 (July 2019): 9524. https://doi.org/10.1038/s41598-019-45934-1
</details>

- <a name="maftools">[maftools](https://bioconductor.org/packages/maftools/)</a> - Summarize, Analyze and Visualize MAF files from TCGA or in house studies. [GitHub](https://github.com/PoisonAlien/maftools). R. <details>
    <summary>Paper</summary>
    Mayakonda, Anand, De-Chen Lin, Yassen Assenov, Christoph Plass, and H. Phillip Koeffler. “Maftools: Efficient and Comprehensive Analysis of Somatic Variants in Cancer.” Genome Research 28, no. 11 (November 2018): 1747–56. https://doi.org/10.1101/gr.239244.118
</details>

- <a name="mutscan">[MutScan](https://github.com/OpenGene/MutScan)</a> - Detect and visualize target mutations by scanning FastQ files directly. C, C++. <details>
    <summary>Paper</summary>
    Chen, Shifu, Tanxiao Huang, Tiexiang Wen, Hong Li, Mingyan Xu, and Jia Gu. “MutScan: Fast Detection and Visualization of Target Mutations by Scanning FASTQ Data.” BMC Bioinformatics 19, no. 1 (January 2018): 16. https://doi.org/10.1186/s12859-018-2024-6
</details>

- <a name="gwastools">[gwasTools](https://github.com/bnwolford/gwasTools)</a> - A collection of R scripts for exploring and plotting GWAS results. Visualization examples.

- <a name="manhattanly">[manhattanly](https://cran.r-project.org/web/packages/manhattanly/)</a> - Interactive Manhattan plots. R.

- <a name="mutcraft">[mutcraft](https://github.com/EmilieT/mutcraft)</a> - R tools to mine & craft somatic mutations from cancer genomes. R.

- <a name="ttplot">[ttplot](https://github.com/YTLogos/ttplot)</a> - Tao Yan's Plot Toolkit, plots LD Heatmap, Manhattan plot. R.

- <a name="vcf2circos">[vcf2circos](https://github.com/bioinfo-chru-strasbourg/vcf2circos)</a> - Python plotly circos visualization from VCF, along with genes, structural variants, CNVs.

## SNP, GWAS databases

- <a name="gnomad">[gnomAD data](https://gnomad.broadinstitute.org/downloads)</a> - [Open access to gnomAD data on multiple cloud providers](https://gnomad.broadinstitute.org/blog/2020-10-open-access-to-gnomad-data-on-multiple-cloud-providers/). <details>
    <summary>Paper</summary>
    Chen, Siwei, Laurent C. Francioli, Julia K. Goodrich, Ryan L. Collins, Masahiro Kanai, Qingbo Wang, Jessica Alföldi, et al. “A Genomic Mutational Constraint Map Using Variation in 76,156 Human Genomes.” Nature 625, no. 7993 (January 2024): 92–100. https://doi.org/10.1038/s41586-023-06045-0<br>
    Karczewski, Konrad J., Laurent C. Francioli, Grace Tiao, Beryl B. Cummings, Jessica Alföldi, Qingbo Wang, Ryan L. Collins, et al. “The Mutational Constraint Spectrum Quantified from Variation in 141,456 Humans.” Nature 581, no. 7809 (May 2020): 434–43. https://doi.org/10.1038/s41586-020-2308-7
</details>

- High-coverage (30X) WGS and analyses of the original 2,504 1kGP samples, and 698 additional samples including 602 trios. More SNPs, InDels. [Data portal](https://www.internationalgenome.org/data-portal/data-collection/30x-grch38). Processed data, hg38: [GVCFs](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20190425_NYGC_GATK/raw_calls_updated/), [annotated SNP/INDEL VCFs](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/), [Phased SNV/INDEL/SV VCFs](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/), [SV VCF](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20210124.SV_Illumina_Integration/), [Sample metadata file with pedigree and sex information](http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt). Detailed methods: QC (Picard Tools), SNV/InDel calling using GATK, [BCFtools](#samtools), VCFtools. Easy and difficult-to-sequence regions, chrX analysis. SV discovery using svtools ([smoove](#smoove), [Manta](#manta), [CNVnator](#cnvnator) tools in the wdl-based [workflow](https://github.com/hall-lab/sv-pipeline)), phasing. Comparison with phase 3 1000 genomes data. [List of tools](https://www.cell.com/action/showFullTableHTML?isHtml=true&tableId=undtbl1&pii=S0092-8674%2822%2900991-6). <details>
    <summary>Paper</summary>
    Byrska-Bishop, Marta, Uday S. Evani, Xuefang Zhao, Anna O. Basile, Haley J. Abel, Allison A. Regier, André Corvelo, et al. “High-Coverage Whole-Genome Sequencing of the Expanded 1000 Genomes Project Cohort Including 602 Trios.” Cell 185, no. 18 (September 2022): 3426–40.e19. https://doi.org/10.1016/j.cell.2022.08.004
</details>

- <a name="atlas-of-variant-age">[Atlas of Variant Age](https://human.genome.dating/)</a> - age estimate of \~45M SNPs. Method - Genealogical Estimation of Variant Age (GEVA), performs similarly to or better than PSMC. https://human.genome.dating/. <details>
    <summary>Paper</summary>
    Albers, Patrick K., and Gil McVean. “Dating Genomic Variants and Shared Ancestry in Population-Scale Sequencing Data.” PLOS Biology 18, no. 1 (January 2020): e3000586. https://doi.org/10.1371/journal.pbio.3000586
</details>

- <a name="causaldb">[CAUSALdb](http://mulinlab.tmu.edu.cn/causaldb/index.html)</a> - curated summary statistics for GWASs, mapped to MeSH terms, Manhattan plot visualization. Download available. <details>
    <summary>Paper</summary>
    Wang, Jianhua, Dandan Huang, Yao Zhou, Hongcheng Yao, Huanhuan Liu, Sinan Zhai, Chengwei Wu, et al. “CAUSALdb: A Database for Disease/Trait Causal Variants Identified Using Summary Statistics of Genome-Wide Association Studies.” Nucleic Acids Research 48, no. D1 (January 2020): D807–16. https://doi.org/10.1093/nar/gkz1026
</details>

- <a name="gwascentral">[GWAScentral](https://www.gwascentral.org)</a> - central GWAS repository. Browser, download. <details>
    <summary>Paper</summary>
    Beck, Tim, Tom Shorter, and Anthony J. Brookes. “GWAS Central: A Comprehensive Resource for the Discovery and Comparison of Genotype and Phenotype Data from Genome-Wide Association Studies.” Nucleic Acids Research 48, no. D1 (January 2020): D933–40. https://doi.org/10.1093/nar/gkz895
</details>

- <a name="phenoscanner">[PhenoScanner V2](http://www.phenoscanner.medschl.cam.ac.uk/)</a> - a curated database from large GWASs. Disease/trait association with genetic variants, gene expression, metabolite and protein levels, and epigenetic markers. Search by any feature. Download, API access. [GitHub](https://github.com/phenoscanner/phenoscanner). R. <details>
    <summary>Paper</summary>
    Kamat, Mihir A., James A. Blackshaw, Robin Young, Praveen Surendran, Stephen Burgess, John Danesh, Adam S. Butterworth, and James R. Staley. “PhenoScanner V2: An Expanded Tool for Searching Human Genotype–Phenotype Associations.” Bioinformatics 35, no. 22 (November 2019): 4851–53. https://doi.org/10.1093/bioinformatics/btz469
</details>

- <a name="gwasatlas">[GWASatlas](https://atlas.ctglab.nl/)</a> resource, analysis of pleiotropy, genetic architecture of complex traits. <details>
    <summary>Paper</summary>
    Watanabe, Kyoko, Sven Stringer, Oleksandr Frei, Maša Umićević Mirkov, Christiaan de Leeuw, Tinca J. C. Polderman, Sophie van der Sluis, Ole A. Andreassen, Benjamin M. Neale, and Danielle Posthuma. “A Global Overview of Pleiotropy and Genetic Architecture in Complex Traits.” Nature Genetics 51, no. 9 (September 2019): 1339–48. https://doi.org/10.1038/s41588-019-0481-0
</details>

- Constrained coding regions (CCRs), analysis of [gnomAD](#gnomad). [GitHub](https://github.com/quinlan-lab/ccr). [Data availability](https://www.nature.com/articles/s41588-018-0294-6#data-availability) section contains links to many genomics datasets. [Supplementary data](https://www.nature.com/articles/s41588-018-0294-6#Sec28): [Supplementary Table 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0294-6/MediaObjects/41588_2018_294_MOESM3_ESM.txt) - Genes with CCRs in the 99th percentile or higher; [Supplementary Table 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0294-6/MediaObjects/41588_2018_294_MOESM4_ESM.txt) - CCRs under purifying selection specifically in humans; [Supplementary Table 3](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0294-6/MediaObjects/41588_2018_294_MOESM5_ESM.txt) - CCR enrichment in Pfam domains; [Supplementary Table 4](https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-018-0294-6/MediaObjects/41588_2018_294_MOESM6_ESM.txt) - Highly constrained CCRs not covered by missense depletion. [CCR Browser](https://s3.us-east-2.amazonaws.com/ccrs/ccr.html), [CCR BED files, autosomes](https://s3.us-east-2.amazonaws.com/ccrs/ccrs/ccrs.autosomes.v2.20180420.bed.gz), [CCR BED file, X chromosome](https://s3.us-east-2.amazonaws.com/ccrs/ccrs/ccrs.xchrom.v2.20180420.bed.gz). <details>
    <summary>Paper</summary>
    Havrilla, James M., Brent S. Pedersen, Ryan M. Layer, and Aaron R. Quinlan. “A Map of Constrained Coding Regions in the Human Genome.” Nature Genetics 51, no. 1 (January 2019): 88–95. https://doi.org/10.1038/s41588-018-0294-6
</details>

- <a name="kgp">[kgp](https://github.com/stephenturner/kgp)</a> - 1000 Genomes Project Metadata R Package, including high-coverage samples. By Stephen Turner.

- [Public cancer GWAS](https://docs.google.com/document/d/13jmOtCNKiB8GPN0oTMJJOSVCQ_MUuO5bIG3zDKFHU0c/edit) by Peter Kraft. [Tweet](https://twitter.com/GENES_PK/status/1418543289968611330?s=20).

### GWAS pipelines

- [GWAS tutorial](https://github.com/MareesAT/GWA_tutorial/) - quality control with PLINK, population stratification (MDS), association tests (binary and quantitative using PLINK), polygenic risk scores. PLINK file formats. Box 1 - GWAS definitions. <details>
    <summary>Paper</summary>
    Marees, Andries T., Hilde de Kluiver, Sven Stringer, Florence Vorspan, Emmanuel Curis, Cynthia Marie-Claire, and Eske M. Derks. “A Tutorial on Conducting Genome-Wide Association Studies: Quality Control and Statistical Analysis.” International Journal of Methods in Psychiatric Research 27, no. 2 (June 2018): e1608. https://doi.org/10.1002/mpr.1608
</details>

- <a name="tractor">[Tractor](https://github.com/Atkinson-Lab/Tractor)</a> - a statistical framework for GWAS analysis considering admixed individuals (local ancestry inference, LAI, estimated using [RFMix2](#rfmix)). Tested on simulated and experimental two-way admixed African-European cohorts. Generates accurate ancestry-specific effect-size estimates and p-values, improves power. It is generally not necessary to include local ancestry in a GWAS model when there is no difference in the estimated effect size between ancestry groups. [Post-QC](https://github.com/Atkinson-Lab/Post-QC) - an automated pipeline for post-genotyping QC, harmonization, phasing, and LA inference. [ancestry_pipeline](#ancestry_pipeline) - helper scripts for inferring local ancestry, performing ancestry-specific PCA, making painted karyogram plots. [Scripts](https://github.com/eatkinson/Tractor_ms_results) to reproduce the paper. The Tractor pipeline is implemented as scripts and Jupyter notebooks on [GitHub](https://github.com/Atkinson-Lab/Tractor). [snowcat](https://github.com/andreyshabalin/snowcat) - Code Alternative for TRACTOR, by [Andrey Shabalin](https://github.com/andreyshabalin). <details>
    <summary>Paper</summary>
    Atkinson, Elizabeth G., Adam X. Maihofer, Masahiro Kanai, Alicia R. Martin, Konrad J. Karczewski, Marcos L. Santoro, Jacob C. Ulirsch, et al. “Tractor Uses Local Ancestry to Enable the Inclusion of Admixed Individuals in GWAS and to Boost Power.” Nature Genetics 53, no. 2 (February 2021): 195–204. https://doi.org/10.1038/s41588-020-00766-y
</details>

- <a name="glimpse">[GLIMPSE](https://odelaneau.github.io/GLIMPSE/)</a> - genotype likelihoods imputation and phasing method. Low WGS (1X) outperforms SNP arrays and is appropriate for GWASs and ancestry inference. Input - a matrix of genotype likelihoods from low-coverage sequencing data. Iterative genotype imputation and haplotype phasing with a Gibbs sampling procedure. Outperforms Beagle, LOIMPUTE, STITCH, GeneImp. [GitHub](https://github.com/odelaneau/GLIMPSE). [Tutorial 1](https://odelaneau.github.io/GLIMPSE/tutorial_b38.html), [tutorial 2](https://odelaneau.github.io/GLIMPSE/tutorial_hg19.html), [tutorial 3](https://odelaneau.github.io/GLIMPSE/tutorial_chrX.html). <details>
    <summary>Paper</summary>
    Rubinacci, Simone, Diogo M. Ribeiro, Robin J. Hofmeister, and Olivier Delaneau. “Efficient Phasing and Imputation of Low-Coverage Sequencing Data Using Large Reference Panels.” Nature Genetics 53, no. 1 (January 2021): 120–26. https://doi.org/10.1038/s41588-020-00756-0<br>
    Chat, Vylyny, Robert Ferguson, Leah Morales, and Tomas Kirchhoff. “Ultra Low-Coverage Whole-Genome Sequencing as an Alternative to Genotyping Arrays in Genome-Wide Association Studies.” Frontiers in Genetics 12 (February 2022): 790445. https://doi.org/10.3389/fgene.2021.790445
</details>

- <a name="shapeit4">[SHAPEIT4](https://odelaneau.github.io/shapeit4/)</a> - Segmented HAPlotype Estimation & Imputation Tool. Haplotype phasing, allows integrating external phasing information (large reference panels, pre-phased variants, long sequencing reads). SNP arrays or sequencing data, fast running time, scalable. Novel methods include (1) the Li and Stephens model to capture long-range haplotype sharing between individuals, (2) the Positional Burrows-Wheeler Transform (PBWT), (3) the compact representation of the solution space. Outperforms SHAPEIT3, [Eagle2](#eagle), Beagle5, tested on UK Biobank, GIAB data. [Website](https://mathgen.stats.ox.ac.uk/genetics_software/shapeit/shapeit.html). <details>
    <summary>Paper</summary>
    Delaneau, Olivier, Jean-François Zagury, Matthew R. Robinson, Jonathan L. Marchini, and Emmanouil T. Dermitzakis. “Accurate, Scalable and Integrative Haplotype Estimation.” Nature Communications 10, no. 1 (November 2019): 5436. https://doi.org/10.1038/s41467-019-13225-y
</details>

- <a name="michigan-imputation-server">[Michigan Imputation Server](https://imputationserver.sph.umich.edu/index.html#!)</a> - phasing and imputation using [Eagle2](#eagle) and [minimac3](https://genome.sph.umich.edu/wiki/Minimac3), outperforms Beagle, [IMPUTE2](#impute2). <details>
    <summary>Paper</summary>
    Das, Sayantan, Lukas Forer, Sebastian Schönherr, Carlo Sidore, Adam E. Locke, Alan Kwong, Scott I. Vrieze, et al. “Next-Generation Genotype Imputation Service and Methods.” Nature Genetics 48, no. 10 (October 2016): 1284–87. https://doi.org/10.1038/ng.3656
</details>

- <a name="eagle">[Eagle](https://www.hsph.harvard.edu/alkes-price/software/)</a> - long-range phasing, improves the following imputation. Benchmarked against Beagle, HAPI-UR, SHAPEIT2, faster, similar or better phasing accuracy. <details>
    <summary>Paper</summary>
    Loh, Po-Ru, Pier Francesco Palamara, and Alkes L. Price. “Fast and Accurate Long-Range Phasing in a UK Biobank Cohort.” Nature Genetics 48, no. 7 (July 2016): 811–16. https://doi.org/10.1038/ng.3571
</details>

- <a name="impute2">[IMPUTE2](https://mathgen.stats.ox.ac.uk/impute/impute_v2.html)</a> - prephasing framework, improves running time and accuracy of the imputation step. In contrast to IMPUTE1's analytical integration strategy, IMPUTE2 uses a haplotype sampling strategy. <details>
    <summary>Paper</summary>
    Howie, Bryan, Christian Fuchsberger, Matthew Stephens, Jonathan Marchini, and Gonçalo R. Abecasis. “Fast and Accurate Genotype Imputation in Genome-Wide Association Studies through Pre-Phasing.” Nature Genetics 44, no. 8 (August 2012): 955–59. https://doi.org/10.1038/ng.2354
</details>

- <a name="gcta">[GCTA](https://yanglab.westlake.edu.cn/software/gcta/#Overview)</a> - genome-wide complex trait analysis testing, estimates the variance explained by all SNPs on a chromosome or the whole genome for a complex trait, instead of testing the association of any particular SNP. Five function types: data management (PLINK, MACH formats), estimation of the genetic relationships from SNPs, mixed linear model analysis of variance explained, estimation of linkage disequilibrium, GWAS simulation. <details>
    <summary>Paper</summary>
    Yang, Jian, S. Hong Lee, Michael E. Goddard, and Peter M. Visscher. “GCTA: A Tool for Genome-Wide Complex Trait Analysis.” The American Journal of Human Genetics 88, no. 1 (January 2011): 76–82. https://doi.org/10.1016/j.ajhg.2010.11.011
</details>

### Ancestry

- <a name="raids">[RAIDS](https://bioconductor.org/packages/RAIDS/)</a> - improved version, tested for ancestry inference from (sc)RNA-seq, ATAC-, ChIP-seq (CTCF, H3K27ac, H3K27me3, H3K4me3), in cancer samples (tested on 16 types). Admixture inference using 5 populations and [ADMIXTURE](#admixture) algorithm. Data synthesis framework - repeatedly adding population reference genomics data with known ancestry to the data of interest with unknown ancestry and assessing performance in inferring ancestry (PCA, five dimensions, K-nearest neighbor clustering). Idea - if ancestry backgrounds match, addition of the reference genomics data will improve performance. <details>
    <summary>Paper</summary>
    Belleau, Pascal, Xintong Li, Astrid Deschênes, Laine Marrah, and Alexander Krasnitz. “A Versatile Set of Computational Tools for Inference of Genetic Ancestry from Human Molecular Data.” Preprint, bioRxiv, October 13, 2026. https://doi.org/10.64898/2026.10.09.758080<br>
    Belleau, Pascal, Astrid Deschênes, Nyasha Chambwe, David A. Tuveson, and Alexander Krasnitz. “Genetic Ancestry Inference from Cancer-Derived Molecular Data across Genomic and Transcriptomic Platforms.” Cancer Research 83, no. 1 (January 2023): 49–58. https://doi.org/10.1158/0008-5472.can-22-0682
</details>

- <a name="gnomix">[Gnomix](https://github.com/AI-sandbox/gnomix)</a> - local ancestry inference (LAI) method, whole genome, higher accuracy, speed. Two stages: a set of classifiers to predict ancestry within genomic windows (Covariance reduction string kernel CovRSK performs best, others - tree-based (RF, XGBoost, etc.), linear (logistic regression, LDA, etc.), SVM, kNN) and Gnofix algorithm for smoothing, automatic phasing. Outperforms [RFMix](#rfmix), ELA, Loter. Applied to reconstruct LAI of dogs. Pretrained models, including human, are available. <details>
    <summary>Paper</summary>
    Hilmarsson, Helgi, Arvind S. Kumar, Míriam Barrabés, Richa Rastogi, Carlos D. Bustamante, Daniel Mas Montserrat, and Alexander G. Ioannidis. “Scalable High Resolution Ancestry Deconvolution for Genomic Data.” Nature Communications 17, no. 1 (July 2026): 9070. https://doi.org/10.1038/s41467-026-75391-0
</details>

- <a name="pclai">[PCLAI](https://github.com/AI-sandbox/pclai)</a> - point cloud local ancestry inference in a continuous coordinate space. Intro about local ancestry inference methods ([Neural Admixture](#neural-admixture), Adamixture, HaploAdmixture, Diet Networks, aegen, SPA, Locator, SABER, HAPAA, HAPMIX, PCAdmix, FLARE, LAMP, [RFMix](#rfmix), [Gnomix](#gnomix), LAI-Net, SALAI-Net, Orchestra). Regress PCA coordinates per chromosome window, with an 𝐿1 objective on coordinates and a permutation-invariant Chamfer dissimilarity term that aligns predicted and target point clouds in the embedding space. Transformer with positional encoding. Pretrained model available. <details>
    <summary>Paper</summary>
    Geleta, Margarita, Daniel Mas Montserrat, Nilah M. Ioannidis, and Alexander G. Ioannidis. “Point Cloud Local Ancestry Inference (PCLAI): Continuous Coordinate-Based Ancestry along the Genome.” Preprint, bioRxiv, March 25, 2026. https://doi.org/10.64898/2026.03.23.713813
</details>

- <a name="ancestryhub">[AncestryHub](https://www.ancestryhub.4dgenome.com/)</a> - web server for global and local ancestry analysis, aMAP (ancestry of Modern Admixed Populations) frontend. Input - VCF format, must have more than 2,000 SNPs per chromosome. Text and visualization output. [Supplementary material](https://www.biorxiv.org/content/10.1101/2025.01.02.630692v1.supplementary-material) - long list of current ancestry tools. <details>
    <summary>Paper</summary>
    Jiang, Sukun, Yangyang Deng, Shuxin Li, Changsheng Jonathan Liu, Jianjun Luo, Xiaojun Zhu, George D. Song, Kui Zhang, Qing Song, and Li Ma. “AncestryHub: A Web Server for Local Ancestry Analysis.” Preprint, bioRxiv, January 3, 2025. https://doi.org/10.1101/2025.01.02.630692
</details>

- <a name="ancestrygrapher">[AncestryGrapher](https://github.com/alisi1989/RFmix2-Pipeline-to-plot)</a> - visualization of global and local ancestry from [RFMIX2](#rfmix). Global Ancestry Painting (GAP) - three separate Python scripts: (i) RFMIX2ToBed4GAP.py; (ii) BedToGAP.py; and (iii) GAP.py. Local Ancestry Painting (LAP) - three separate Python scripts: (i) RFMIX2ToBed.py; (ii) BedToLAP.py; and (iii) LAP.py. <details>
    <summary>Paper</summary>
    Lisi, Alessandro, and Michael C. Campbell. “AncestryGrapher Toolkit: Python Command-Line Pipelines to Visualize Global- and Local- Ancestry Inferences from the RFMIX Version 2 Software.” Bioinformatics 40, no. 11 (November 2024): btae616. https://doi.org/10.1093/bioinformatics/btae616
</details>

- Ancestry prediction for PDX models in PDXNet. Ancestry estimation pipeline on the Seven Bridges Genomics Cancer Genomics Cloud. [SNPweights](#snpweights) is the core algorithm, with a custom weight panel. Methods and data for building the reference panel. Power analysis for the number of samples in each ancestry category needed to detect dominant driver mutations (150-300 samples needed). <details>
    <summary>Paper</summary>
    Lott, Paul C., Katherine Chiu, Juanita Elizabeth Quino, April Pangia Vang, Michael W. Lloyd, Anuj Srivastava, Jeffrey H. Chuang, Luis G. Carvajal-Carmona, and PDXNet Consortium. “Development and Application of Genetic Ancestry Reconstruction Methods to Study Diversity of Patient-Derived Models in the NCI PDXNet Consortium.” Cancer Research Communications 4, no. 8 (August 2024): 2147–52. https://doi.org/10.1158/2767-9764.crc-23-0417
</details>

- <a name="aeon">[AEon](https://github.com/GenomicRisk/aeon)</a> - ancestry estimation tool on the 26 reference populations of the 1000 genomes project. Input: VCF/BCF files. Output: CSV, visualization of the first three PC components. Reference alleles included (128097 ancestry-informative loci). Uses ADMIXTURE-like model by maximum likelihood, identical results, fast, memory efficient. Python. [Docker](https://hub.docker.com/r/naomiwren/aeon). <details>
    <summary>Paper</summary>
    Warren, Naomi M., and Mark Pinese. “AEon: A Global Genetic Ancestry Estimation Tool.” Preprint, bioRxiv, June 22, 2024. https://doi.org/10.1101/2024.06.18.599246
</details>

- A harmonized collection of deeply sequenced, phased human genomes from the 1000 Genomes Project (1kGP) and Human Genome Diversity Project (HGDP). SNPs, InDels, SVs, investigation of population structure. Python, implemented using [Hail.is](https://hail.is/) data structures. [Tutorials](https://github.com/atgu/hgdp_tgp/tree/master/tutorials), five Jupyter notebooks demonstrating QC of sequencing data, relatedness inference and PCA, calculating statistics by population, analyzing genetic divergence, and applying ancestry analysis to a new dataset using HGDP+1kGP as a reference panel. <details>
    <summary>Paper</summary>
    Koenig, Zan, Mary T. Yohannes, Lethukuthula L. Nkambule, Xuefang Zhao, Julia K. Goodrich, Heesu Ally Kim, Michael W. Wilson, et al. “A Harmonized Public Resource of Deeply Sequenced Diverse Human Genomes.” Genome Research 34, no. 5 (May 2024): 796–809. https://doi.org/10.1101/gr.278378.123
</details>

- <a name="snvstory">[snvstory](https://github.com/nch-igm/snvstory)</a> - ancestry inference at subcontinental level (36 populations). Three independent machine learning approaches (XGBoost on [gnomAD](#gnomad), SVM on 1kGP and SGDP). Input - GATK-processed VCF files. Related samples removed following KING analysis. Feature importance analysis (SHAP) prioritizes ancestry-associated genes (Fig. 3, Table S2 lists top 20). Exonic regions are as good as whole genome data. Compared with [ADMIXTURE](#admixture) and [RFMix](#rfmix), similar performance. <details>
    <summary>Paper</summary>
    Bollas, Audrey E., Andrei Rajkovic, Defne Ceyhan, Jeffrey B. Gaither, Elaine R. Mardis, and Peter White. “SNVstory: Inferring Genetic Ancestry from Genome Sequencing Data.” BMC Bioinformatics 25, no. 1 (February 2024): 76. https://doi.org/10.1186/s12859-024-05703-y
</details>

- <a name="neural-admixture">[Neural ADMIXTURE](https://github.com/AI-sandbox/neural-admixture)</a> - fast autoencoder network implementing [ADMIXTURE](#admixture) principles to decompose genomes into fractional cluster assignments with each cluster representing a vector of DNA marker frequencies. Analog - NMF implemented as autoencoder. SNPs are encoded as 0, 1. Multi-head Neural ADMIXTURE combines multiple decoders to simultaneously obtain different clusters (aka ADMIXTURE runs with different priors for numbers of clusters). Encoders can be nonlinear, decoder - linear to help interpretability. Binary cross entropy loss function to minimize. Compared with ADMIXTURE, AIStructure, TeraStructure, HaploNet. PyTorch implementation. <details>
    <summary>Paper</summary>
    Dominguez Mantes, Albert, Daniel Mas Montserrat, Carlos D. Bustamante, Xavier Giró-i-Nieto, and Alexander G. Ioannidis. “Neural ADMIXTURE for Rapid Genomic Clustering.” Nature Computational Science 3, no. 7 (July 2023): 621–29. https://doi.org/10.1038/s43588-023-00482-7
</details>

- <a name="ethseq">[EthSEQ](https://github.com/cibiobcg/EthSEQ)</a> - R package for ancestry analysis from whole-exome and targeted sequencing data, supporting BAM, VCF, and GDS files. Provides models for continental-level ancestry analysis, accepts models in GDS format for other types. Input - reference genotype data of individuals with known ethnicity (e.g., 1000 genomes) and either BAM files or VCF data. PCA using SNPRelate R package. Compared with fastSTRUCTURE. Multi-step refinement improves performance. 2000 SNPs are sufficient to reach more than 98% precision. Basic visualization capabilities (2D and 3D PCA plots). Predictions for [TCGA](https://github.com/cibiobcg/EthSEQ_Data/blob/master/EthSEQ_Calls_TCGA_CancerCell2020_PMID32396860/EthSEQ_Calls_TCGA_CancerCell2020_PMID32396860.txt), [example output](https://github.com/cibiobcg/EthSEQ_Data/tree/master/example_outputs). <details>
    <summary>Paper</summary>
    Dalfovo, Davide, and Alessandro Romanel. “Analysis of Genetic Ancestry from NGS Data Using EthSEQ.” Current Protocols 3, no. 2 (February 2023): e663. https://doi.org/10.1002/cpz1.663<br>
    Romanel, Alessandro, Tuo Zhang, Olivier Elemento, and Francesca Demichelis. “EthSEQ: Ethnicity Annotation from Whole Exome Sequencing Data.” Bioinformatics 33, no. 15 (August 2017): 2402–4. https://doi.org/10.1093/bioinformatics/btx165
</details>

- <a name="ancestry_pipeline">[ancestry_pipeline](https://github.com/armartin/ancestry_pipeline)</a> - Ancestry pipeline tutorial, by Alicia Martin. Provides helper scripts for inferring local ancestry, performing ancestry-specific PCA, etc. <details>
    <summary>Paper</summary>
    Carrot-Zhang, Jian, Seunghun Han, Wanding Zhou, Jeffrey S. Damrauer, Anab Kemal, Ashton C. Berger, Matthew Meyerson, et al. “Analytical Protocol to Identify Local Ancestry-Associated Molecular Features in Cancer.” STAR Protocols 2, no. 4 (December 2021): 100766. https://doi.org/10.1016/j.xpro.2021.100766
</details>

- <a name="somalier">[somalier](https://github.com/brentp/somalier)</a> - fast sample-swap and relatedness checks on BAMs/CRAMs/VCFs/GVCFs, by Brent Pedersen. Commands: extract, relate, ancestry, find-sites. [Ancestry prediction wiki](https://github.com/brentp/somalier/wiki/ancestry). <details>
    <summary>Paper</summary>
    Pedersen, Brent S., Preetida J. Bhetariya, Joe Brown, Stephanie N. Kravitz, Gabor Marth, Randy L. Jensen, Mary P. Bronner, Hunter R. Underhill, and Aaron R. Quinlan. “Somalier: Rapid Relatedness Estimation for Cancer and Germline Studies Using Efficient Genome Sketches.” Genome Medicine 12, no. 1 (July 2020): 62. https://doi.org/10.1186/s13073-020-00761-2
</details>

- TCGA ancestry. Ancestry-centric analysis of somatic alterations, methylation, mRNA and miRNA expression, and DNA methylation across TCGA tumor types. Ancestry effects are tissue specific. Methods, tools, [GitHub](https://github.com/jcarrotzhang/ancestry-from-panel/tree/master/GDAN_AIM). [Supplementary material](https://www.cell.com/cancer-cell/fulltext/S1535-6108(20)30211-7#supplementaryMaterial): Table S1 - Admixture and Ethnicity Calls of all TCGA samples. Table S2. Mutation Associations with FBXW7, Alexandrov signatures. Table S3. Methylation Associations, genes associated with ancestry, models corrected for various confounders. Table S4. mRNA Associations. Table S5. miRNA Associations. <details>
    <summary>Paper</summary>
    Carrot-Zhang, Jian, Nyasha Chambwe, Jeffrey S. Damrauer, Theo A. Knijnenburg, A. Gordon Robertson, Christina Yau, Wanding Zhou, et al. “Comprehensive Analysis of Genetic Ancestry and Its Molecular Correlates in Cancer.” Cancer Cell 37, no. 5 (May 2020): 639–54.e6. https://doi.org/10.1016/j.ccell.2020.04.012
</details>

- <a name="graf-pop">[GRAF-pop](https://github.com/ncbi/dbsnp/tree/graf-pop-test/Frequency%20Project/graf-pop)</a> - a distance-based ancestry inference method used by dbGAP, uses 10K but works with as low as 150 SNPs. Barycentric coordinates, directly interpretable. Outperforms [EIGENSTRAT](#eigenstrat), [FastPCA](#fastpca), FlashPCA, especially when genotypes are sparse. [SNPweights](#snpweights) performs poorly. <details>
    <summary>Paper</summary>
    Jin, Yumi, Alejandro A. Schaffer, Michael Feolo, J. Bradley Holmes, and Brandi L. Kattman. “GRAF-Pop: A Fast Distance-Based Method to Infer Subject Ancestry from Multiple Genotype Datasets without Principal Components Analysis.” G3 Genes|Genomes|Genetics 9, no. 8 (August 2019): 2447–61. https://doi.org/10.1534/g3.118.200925
</details>

- Ancestry visualization considerations. PCA has limitations, generative topological mapping (GTM) is better, tSNE or UMAP recommended. [GTM visualization tutorial](https://github.com/hagax8/ancestry_viz) (Python), [1000 genomes visualization](https://lovingscience.com/ancestries/). <details>
    <summary>Paper</summary>
    Gaspar, Héléna A., and Gerome Breen. “Probabilistic Ancestry Maps: A Method to Assess and Visualize Population Substructures in Genetics.” BMC Bioinformatics 20, no. 1 (March 2019): 116. https://doi.org/10.1186/s12859-019-2680-1
</details>

- <a name="aips">[AIPS](https://github.com/biomedicaldatascience/AIPS)</a> - Ancestry Inference using Principal Component analysis and Spatial analysis, R package. Distance-based, incorporates an Inverse Distance Weighted (IDW) interpolation method from spatial analysis. Compared with [EIGENSTRAT](#eigenstrat), [STRUCTURE](#structure), fastSTRUCTURE, and [ADMIXTURE](#admixture) (each briefly described). AIPS and EIGENSTRAT principal components and eigenvalues are highly correlated (close to 1). R. <details>
    <summary>Paper</summary>
    Byun, Jinyoung, Younghun Han, Ivan P. Gorlov, Jonathan A. Busam, Michael F. Seldin, and Christopher I. Amos. “Ancestry Inference Using Principal Component Analysis and Spatial Analysis: A Distance-Based Analysis to Account for Population Substructure.” BMC Genomics 18, no. 1 (October 2017): 789. https://doi.org/10.1186/s12864-017-4166-8
</details>

- <a name="akt">[AKT](https://github.com/Illumina/akt)</a> - ancestry and kinship toolkit by Illumina team. Detects related samples, ancestry, calculates correlation between variants, clustering, Mendelian consistency. Input: multi-sample BCF file, no thinning required. Pre-built hg19 and hg38 1000 genomes PCA coordinates, projection of samples on them, visualization. Algorithms and results are similar to PLINK, KING, faster. [Documentation](https://illumina.github.io/akt/). C++, command line. <details>
    <summary>Paper</summary>
    Arthur, Rudy, Ole Schulz-Trieglaff, Anthony J. Cox, and Jared O’Connell. “AKT: Ancestry and Kinship Toolkit.” Bioinformatics 33, no. 1 (January 2017): 142–44. https://doi.org/10.1093/bioinformatics/btw576
</details>

- <a name="fastpca">[FastPCA](https://github.com/DReichLab/EIG)</a> - population stratification by genotype, identifying SNPs differentiating subpopulations. Uses random matrix theory ([blanczos](http://tygert.com/blanczos.pdf) method) to approximate top PCs, reduced time and memory to linear scaling with the number of individuals. Compared with smartpca, PLINK2-pca, flashpca. Accuracy assessment on simulated data, nearly identical to PLINK2-pca. Combined with [SNPweights](#snpweights) annotations. Applied to a [GERA](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000674.v1.p1) cohort of over 60K EAs genotyped on over 670K SNP array, filtered by QC (no sex, close relatedness, non-European, non-autosomal, rare variants) and Hardy-Weinberg Equilibrium test and several rounds of LD pruning. Identified 5 subpopulations. C++, R. <details>
    <summary>Paper</summary>
    Galinsky, Kevin J., Gaurav Bhatia, Po-Ru Loh, Stoyan Georgiev, Sayan Mukherjee, Nick J. Patterson, and Alkes L. Price. “Fast Principal-Component Analysis Reveals Convergent Evolution of ADH1B in Europe and East Asia.” The American Journal of Human Genetics 98, no. 3 (March 2016): 456–72. https://doi.org/10.1016/j.ajhg.2015.12.022
</details>

- <a name="rfmix">[RFMix](https://github.com/slowkoni/rfmix)</a> - local ancestry inference (LAI), a discriminative approach that models ancestry along an admixed chromosome given observed haplotype sequences of reference ancestry (known or inferred). Phased chromosomes from reference populations (HapMap3) are divided into windows and, within each window, a random forest is trained to distinguish ancestry by using reference data and generates a fractional vote for each ancestry that are summed producing posterior ancestry probabilities within each window. These posterior probabilities are used for determining the most likely sequence of ancestry across windows via MAP inference. Phasing using Beagle. Outperforms LAMP-HAP, SupportMix. [Manual](https://github.com/slowkoni/rfmix/blob/master/MANUAL.md). <details>
    <summary>Paper</summary>
    Maples, Brian K., Simon Gravel, Eimear E. Kenny, and Carlos D. Bustamante. “RFMix: A Discriminative Modeling Approach for Rapid and Robust Local-Ancestry Inference.” The American Journal of Human Genetics 93, no. 2 (August 2013): 278–88. https://doi.org/10.1016/j.ajhg.2013.06.020
</details>

- <a name="snpweights">[SNPweights](https://www.hsph.harvard.edu/alkes-price/software/)</a> - ancestry inference using SNP weights from external reference panels. Greater accuracy than ancestry-informative markers (AIMs are 10-fold more informative than random SNPs for ancestry inference). PCA on the reference panel, prediction of PCs for the unseen samples. SNPs excluded: chrX, A/T, C/G. Predicted PCs using genome-wide SNPs have the highest accuracy. SNP weights for various populations are available. <details>
    <summary>Paper</summary>
    Chen, Chia-Yen, Samuela Pollack, David J. Hunter, Joel N. Hirschhorn, Peter Kraft, and Alkes L. Price. “Improved Ancestry Inference Using Weights from External Reference Panels.” Bioinformatics 29, no. 11 (June 2013): 1399–406. https://doi.org/10.1093/bioinformatics/btt144
</details>

- <a name="admixture">[ADMIXTURE](https://dalexander.github.io/admixture/)</a> - ancestry estimation using a model-based approach. Similar model as in [STRUCTURE](#structure), FRAPPE, detailed description of model similarities and differences, fast numerical optimization algorithm. Contrasted with PCA-based [EIGENSTRAT](#eigenstrat), STRUCTURE, nearly the same speed (as EIGENSTRAT) and performance on experimental and simulated data. Binaries for Linux and Mac. [Manual](https://dalexander.github.io/admixture/admixture-manual.pdf). <details>
    <summary>Paper</summary>
    Alexander, David H., John Novembre, and Kenneth Lange. “Fast Model-Based Estimation of Ancestry in Unrelated Individuals.” Genome Research 19, no. 9 (September 2009): 1655–64. https://doi.org/10.1101/gr.094052.109
</details>

- <a name="eigenstrat">[EIGENSTRAT](https://www.hsph.harvard.edu/alkes-price/software/)</a> - PCA-based population stratification correction method, [FAQ](https://www.hsph.harvard.edu/alkes-price/eigensoft-frequently-asked-questions/). [GitHub](https://github.com/DReichLab/EIG) source code, Linux support, C. <details>
    <summary>Paper</summary>
    Price, Alkes L., Nick J. Patterson, Robert M. Plenge, Michael E. Weinblatt, Nancy A. Shadick, and David Reich. “Principal Components Analysis Corrects for Stratification in Genome-Wide Association Studies.” Nature Genetics 38, no. 8 (August 2006): 904–9. https://doi.org/10.1038/ng1847
</details>

- <a name="structure">[STRUCTURE](https://web.stanford.edu/group/pritchardlab/structure.html)</a> - a model-based clustering method for inferring population structure from genotypes and assigning individuals to populations. Assumptions - K populations (may be unknown), each is characterized by a set of allele frequencies at each locus, loci are unlinked and in linkage equilibrium and Hardy-Weinberg equilibrium in populations. Model-based clustering, observations from each cluster are random draws from some parametric model. Inference using a Bayesian approach. MCMC and Gibbs sampling, overview in the [appendix](https://academic.oup.com/genetics/article/155/2/945/6048111#325587632). <details>
    <summary>Paper</summary>
    Pritchard, Jonathan K., Matthew Stephens, and Peter Donnelly. “Inference of Population Structure Using Multilocus Genotype Data.” Genetics 155, no. 2 (June 2000): 945–59. https://doi.org/10.1093/genetics/155.2.945
</details>

- <a name="kgp2anc">[kgp2anc](https://github.com/freeseek/kgp2anc)</a> - A protocol to estimate global ancestry starting from raw Illumina data.

- <a name="ancestryinformativemarkers">[ancestryinformativemarkers](https://github.com/leipzig/ancestryinformativemarkers)</a> - Public AIMs, by [Jeremy Leipzig](https://github.com/leipzig).

- AIM panels have been developed for European Americans (Paschou et al., 2008; Price et al., 2008; Seldin and Price, 2008; Tian et al., 2008) and Latino Americans (Galanter et al., 2012). [Source](https://doi.org/10.1093/bioinformatics/btt144).

### eQTLs

- <a name="eqtl-catalog">[The eQTL catalog](https://www.ebi.ac.uk/eqtl/)</a> provides uniformly processed gene expression, imputed genotypes, and splicing QTLs from [29 human public studies](https://www.ebi.ac.uk/eqtl/Studies/) (GTEx, BLUEPRINT, GEUVADIS etc.). 69 distinct cell types and tissues, harmonized using [Zooma](https://www.ebi.ac.uk/spot/zooma/) ontology annotation. High reproducibility across datasets. [Methods, pipelines, and code](https://www.ebi.ac.uk/eqtl/Methods/) for RNA-seq quantification, QC and normalization, genotype QC and imputation, association testing. [FTP](ftp://ftp.ebi.ac.uk/pub/databases/spot/eQTL) with tab-delimited and HDF5 data summarized by chromosome, SNP, study etc. [Links to all tab-delimited files](https://github.com/kauralasoo/eQTL-Catalogue-resources/blob/master/tabix/). [REST API](https://www.ebi.ac.uk/eqtl/api-docs/), [Tabix](https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources/blob/master/tutorials/tabix_use_case.md), and [Python](https://github.com/eQTL-Catalogue/eQTL-SumStats/blob/master/querying_hdf5_basics.ipynb) access options are available. <details>
    <summary>Paper</summary>
    Kerimov, Nurlan, James D. Hayhurst, Kateryna Peikova, Jonathan R. Manning, Peter Walter, Liis Kolberg, Marija Samoviča, et al. “A Compendium of Uniformly Processed Human Gene Expression and Splicing Quantitative Trait Loci.” Nature Genetics 53, no. 9 (September 2021): 1290–99. https://doi.org/10.1038/s41588-021-00924-w
</details>

- <a name="qtltools">[QTLtools](https://qtltools.github.io/qtltools/)</a> - A complete tool set for molecular QTL discovery and analysis. Has `mbv` mode to match BAM to VCF, PCA, functional enrichment, colocalization analyses, more. C++. <details>
    <summary>Paper</summary>
    Delaneau, Olivier, Halit Ongen, Andrew A. Brown, Alexandre Fort, Nikolaos I. Panousis, and Emmanouil T. Dermitzakis. “A Complete Tool Set for Molecular QTL Discovery and Analysis.” Nature Communications 8, no. 1 (May 2017): 15452. https://doi.org/10.1038/ncomms15452
</details>

### Polygenic risk score

- [Polygenic risk score (PRS) analysis guidelines and tutorial](https://choishingwan.github.io/PRS-Tutorial/). PRS is an estimate of an individual’s genetic liability to a trait or disease, calculated according to their genotype profile and relevant genome-wide association study (GWAS) data. Box 1 - definitions. Several options for how PRSs are calculated. Data and R/command line examples using PLINK, PRSice-2, LDpred-2 and lassosum for QC of base and target data, PRS calculations, visualizing results. <details>
    <summary>Paper</summary>
    Choi, Shing Wan, Timothy Shin-Heng Mak, and Paul F. O’Reilly. “Tutorial: A Guide to Performing Polygenic Risk Score Analyses.” Nature Protocols 15, no. 9 (September 2020): 2759–72. https://doi.org/10.1038/s41596-020-0353-1
</details>

- <a name="pgsc_calc">[pgsc_calc](https://github.com/PGScatalog/pgsc_calc)</a> - The Polygenic Score Catalog Calculator. Nextflow. <details>
    <summary>Paper</summary>
    Lambert, Samuel A., Benjamin Wingfield, Joel T. Gibson, Laurent Gil, Santhi Ramachandran, Florent Yvon, Shirin Saverimuttu, et al. “Enhancing the Polygenic Score Catalog with Tools for Score Calculation and Ancestry Normalization.” Nature Genetics 56, no. 10 (October 2024): 1989–94. https://doi.org/10.1038/s41588-024-01937-x
</details>

### Regulatory

- <a name="3dgeod">[3DGeOD](https://www.csuligroup.com/3DGeOD/home)</a> - The 3D Genome Organization in Disease curated database of disease-associated genetic variants (inter-chromosomal translocations ICTs from Mitelman, COSMIC, ChimerPub databases, SVs from dbSNP, ClinVar, SNPs from [eQTL catalogue](#eqtl-catalog)) disrupting 3D structure (Hi-C data from 4D Nucleome, territory, compartment, TAD, loop boundaries) and the associated gene expression in 35 tissue/cell types. Search for curated associations, predicted with [3DFunc](https://github.com/CSUBioGroup/3DFunc), a two-phase scoring algorithm to prioritize gene expression changes associated with 3D changes. [GitHub](https://github.com/CSUBioGroup/3DFunc). <details>
    <summary>Paper</summary>
    Tang, Li, Matthew C. Hill, Mingxing He, Junhao Chen, Zirui Wang, Patrick T. Ellinor, and Min Li. “A 3D Genome Atlas of Genetic Variants and Their Pathological Effects in Cancer.” Advanced Science 12, no. 19 (May 2025): e2408420. https://doi.org/10.1002/advs.202408420
</details>

- <a name="abc">[Activity-by-Contact (ABC) Model](https://www.engreitzlab.org/resources/)</a> predicting SNP-enhancer regulatory pairs. [Predictions](ftp://ftp.broadinstitute.org/outgoing/lincRNA/ABC/AllPredictions.AvgHiC.ABC0.015.minus150.ForABCPaperV3.txt.gz) in 131 cell types and tissues (all element-gene connections with ABC scores >= 0.015). [GitHub](https://github.com/broadinstitute/ABC-Enhancer-Gene-Prediction). <details>
    <summary>Paper</summary>
    Nasser, Joseph, Drew T. Bergman, Charles P. Fulco, Philine Guckelberger, Benjamin R. Doughty, Tejal A. Patwardhan, Thouis R. Jones, et al. “Genome-Wide Enhancer Maps Link Risk Variants to Disease Genes.” Nature 593, no. 7858 (May 2021): 238–43. https://doi.org/10.1038/s41586-021-03446-x<br>
    Fulco, Charles P., Joseph Nasser, Thouis R. Jones, Glen Munson, Drew T. Bergman, Vidya Subramanian, Sharon R. Grossman, et al. “Activity-by-Contact Model of Enhancer–Promoter Regulation from Thousands of CRISPR Perturbations.” Nature Genetics 51, no. 12 (December 2019): 1664–69. https://doi.org/10.1038/s41588-019-0538-0
</details>

- <a name="fenrir">[FENRIR](https://fenrir.flatironinstitute.org/)</a> - Tissue-specific enhancer functional networks for associating SNPs in distal regulatory regions to disease. Integrates thousands of disparate epigenetic and functional genomics datasets to infer tissue-specific functional relationships between enhancers for 140 diverse human tissues and cell types, providing a regulatory-region-centric approach to systematically identify disease-associated enhancers. First, a Bayesian integration model creates tissue-specific enhancer functional networks, and, second, a network-based machine-learning model (elastic net) prioritizes disease-enhancer associations in a tissue-specific manner. Outperforms EMERGE, applied to autism variants. [GitHub](https://github.com/xichensf/fenrir). <details>
    <summary>Paper</summary>
    Chen, Xi, Jian Zhou, Ran Zhang, Aaron K. Wong, Christopher Y. Park, Chandra L. Theesfeld, and Olga G. Troyanskaya. “Tissue-Specific Enhancer Functional Networks for Associating Distal Regulatory Regions to Disease.” Cell Systems 12, no. 4 (April 2021): 353–62.e6. https://doi.org/10.1016/j.cels.2021.02.002
</details>

- <a name="sempl">[SEMpl](https://github.com/Boyle-Lab/SEM_CPP)</a> - predict the impact of SNPs on TF binding. Uses ChIP-seq data, DNAse-seq, and PWMs. Simulate all possible SNPs in PWMs, estimate effect on ChIP signal. C, C++. <details>
    <summary>Paper</summary>
    Nishizaki, Sierra S., Natalie Ng, Shengcheng Dong, Robert S. Porter, Cody Morterud, Colten Williams, Courtney Asman, Jessica A. Switzenberg, and Alan P. Boyle. “Predicting the Effects of SNPs on Transcription Factor Binding Affinity.” Bioinformatics 36, no. 2 (January 2020): 364–72. https://doi.org/10.1093/bioinformatics/btz612
</details>

- <a name="atsnp">[atSNP](http://atsnp.biostat.wisc.edu/)</a> - search for effects of SNPs on transcription factor binding. DB of 37 billion variant-motif pairs. Search by SNP IDs, window of SNPs, genomic location, gene, transcription factor. <details>
    <summary>Paper</summary>
    Shin, Sunyoung, Rebecca Hudson, Christopher Harrison, Mark Craven, and Sündüz Keleş. “atSNP Search: A Web Resource for Statistically Evaluating Influence of Human Genetic Variation on Transcription Factor Binding.” Bioinformatics 35, no. 15 (August 2019): 2657–59. https://doi.org/10.1093/bioinformatics/bty1010
</details>

- <a name="snp2tfbs">[SNP2TFBS](https://ccg.epfl.ch/snp2tfbs/)</a> is a Web interface aimed at studying variations (SNPs/indels) that affect transcription factor binding (TFB) in the human genome. <details>
    <summary>Paper</summary>
    Kumar, Sunil, Giovanna Ambrosini, and Philipp Bucher. “SNP2TFBS – A Database of Regulatory SNPs Affecting Predicted Transcription Factor Binding Site Affinity.” Nucleic Acids Research 45, no. D1 (January 2017): D139–44. https://doi.org/10.1093/nar/gkw1064
</details>

## InDels

- <a name="mindthegap">[MindTheGap](https://gatb.inria.fr/software/mind-the-gap/)</a> - detection and assembly of DNA insertion variants. [GitHub](https://github.com/GATB/MindTheGap). C++. <details>
    <summary>Paper</summary>
    Rizk, Guillaume, Anaïs Gouin, Rayan Chikhi, and Claire Lemaitre. “MindTheGap: Integrated Detection and Assembly of Short and Long Insertions.” Bioinformatics 30, no. 24 (December 2014): 3451–57. https://doi.org/10.1093/bioinformatics/btu545
</details>

- <a name="abra">[ABRA](https://github.com/mozack/abra)</a> - Assembly Based ReAligner. It uses localized assembly (de Bruijn graph) and global realignment to align reads more accurately, thus improving downstream analysis (detection of indels and complex variants in particular). For exome sequencing, requires targets in BED file. Extended with Cadabra, somatic indel variant caller. Java, C++. <details>
    <summary>Paper</summary>
    Mose, Lisle E., Matthew D. Wilkerson, D. Neil Hayes, Charles M. Perou, and Joel S. Parker. “ABRA: Improved Coding Indel Detection via Assembly-Based Realignment.” Bioinformatics 30, no. 19 (October 2014): 2813–15. https://doi.org/10.1093/bioinformatics/btu376
</details>

- <a name="pindel">[Pindel](http://gmt.genome.wustl.edu/packages/pindel/)</a> - breakpoints of large deletions, medium-sized insertions, inversions, tandem duplications and other structural variants. C++. <details>
    <summary>Paper</summary>
    Ye, Kai, Marcel H. Schulz, Quan Long, Rolf Apweiler, and Zemin Ning. “Pindel: A Pattern Growth Approach to Detect Break Points of Large Deletions and Medium Sized Insertions from Paired-End Short Reads.” Bioinformatics 25, no. 21 (November 2009): 2865–71. https://doi.org/10.1093/bioinformatics/btp394
</details>

## CNV, SV

- Review of structural variant callers. De novo-based approaches (graph- or scaffold-based), short-read DNA-seq and RNA-seq (gene fusion) mapping, long-read (PacBio, Oxford Nanopore) mapping, multimethods approaches. SV calling from newer technologies, such as optical mapping, strand-seq, 10X Genomics linked reads, Hi-C. Brief description of tools, their performance, references to reviews. [Table 1](https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1828-7/tables/1) - categorized list of tools, brief description and links. <details>
    <summary>Paper</summary>
    Mahmoud, Medhat, Nastassia Gobet, Diana Ivette Cruz-Dávalos, Ninon Mounier, Christophe Dessimoz, and Fritz J. Sedlazeck. “Structural Variant Calling: The Long and the Short of It.” Genome Biology 20, no. 1 (November 2019): 246. https://doi.org/10.1186/s13059-019-1828-7
</details>

- Benchmarking of 15 WGS-based structural variant callers (focusing on deletions), selected out of 55 (Supplementary Table 1). Gold standard - homozygous deletions in inbred mouse chromosomes. [Lumpy](#lumpy), [Manta](#manta) give the most optimal performance under various test strategies. [GitHub](https://github.com/Mangul-Lab-USC/benchmarking_SV), [Tweet](https://twitter.com/brent_p/status/1265803854785855490?s=20). <details>
    <summary>Paper</summary>
    Sarwal, Varuni, Sebastian Niehus, Ram Ayyala, Minyoung Kim, Aditya Sarkar, Sei Chang, Angela Lu, et al. “A Comprehensive Benchmarking of WGS-Based Deletion Structural Variant Callers.” Briefings in Bioinformatics 23, no. 4 (July 2022): bbac221. https://doi.org/10.1093/bib/bbac221
</details>

- Benchmarking of seven SV callers (BreakDancer, [Pindel](#pindel), [Delly](#delly), [Lumpy](#lumpy), [Manta](#manta), [GRIDSS](#gridss), [SvABA](#svaba)) to detect different SV types, sizes, the effect of SV abundance and sequencing coverage, sequence similarity, biases (GC content and homopolymers), and mapping quality. Overview of read-pair, read-depth, split-read, and local assembly. SV types and definitions. Manta, Lumpy, or GRIDSS perform well. [Supplementary material](https://academic.oup.com/bib/article/22/3/bbaa056/5831479#supplementary-data) - code examples. <details>
    <summary>Paper</summary>
    Gong, Tingting, Vanessa M. Hayes, and Eva K. F. Chan. “Detection of Somatic Structural Variants from Short-Read Next-Generation Sequencing Data.” Briefings in Bioinformatics 22, no. 3 (May 2021): bbaa056. https://doi.org/10.1093/bib/bbaa056
</details>

- Benchmarking of structural variant detection tools. Introduction to types of structural variants. No tool detects all. Table 1 prioritizes best tools for deletion, duplication, insertion, inversion detection. <details>
    <summary>Paper</summary>
    Kosugi, Shunichi, Yukihide Momozawa, Xiaoxi Liu, Chikashi Terao, Michiaki Kubo, and Yoichiro Kamatani. “Comprehensive Evaluation of Structural Variation Detection Algorithms for Whole Genome Sequencing.” Genome Biology 20, no. 1 (June 2019): 117. https://doi.org/10.1186/s13059-019-1720-5
</details>

- Benchmark of 10 CNV callers. [LUMPY](#lumpy) performs best overall, Canvas is good for high specificity, [CNVnator](#cnvnator) and RDXplorer are good for high sensitivity. Table 1 summarizes functionality of each caller. Used the Database of Genomic Variants as a gold standard, called CNVs from NA12878 genome. <details>
    <summary>Paper</summary>
    Zhang, Le, Wanyu Bai, Na Yuan, and Zhenglin Du. “Comprehensively Benchmarking Applications for Detecting Copy Number Variation.” PLOS Computational Biology 15, no. 5 (May 2019): e1007069. https://doi.org/10.1371/journal.pcbi.1007069
</details>

- <a name="topsicle">[Topsicle](https://github.com/jaeyoungchoilab/Topsicle)</a> - telomere length estimation from long-read sequencing (PacBio, ONT, FASTA format). Intro to short-read telomere length (TelSeq, K-seek, Computel, Telomerecast, TelomereHunter) and long-read methods (TLD, Telogator, TeloNum). K-mer estimation, calculating their density, changepoint detection to estimate telomere length. <details>
    <summary>Paper</summary>
    Nguyen, Linh, and Jae Young Choi. “Topsicle: A Method for Estimating Telomere Length from Whole Genome Long-Read Sequencing Data.” Genome Biology 26, no. 1 (September 2025): 295. https://doi.org/10.1186/s13059-025-03783-4
</details>

- <a name="reconplot">[ReConPlot](https://github.com/cortes-ciriano-lab/ReConPlot)</a> - R package for visualization of genomic rearrangements (CNVs and SVs). Input - BED file with an indicator column. Deletion-like SVs (DEL) are represented as '+-', duplication-like SVs (DUP) as '-+', tail-to-tail inversions (t2tInv) as '--', and head-to-head inversions (h2hInv) as '++'. <details>
    <summary>Paper</summary>
    Espejo Valle-Inclán, Jose, and Isidro Cortés-Ciriano. “ReConPlot: An R Package for the Visualization and Interpretation of Genomic Rearrangements.” Bioinformatics 39, no. 12 (December 2023): btad719. https://doi.org/10.1093/bioinformatics/btad719
</details>

- <a name="svafotate">[SVAFotate](https://github.com/fakedrtom/SVAFotate)</a> - Annotate a ([lumpy](#lumpy)) structural variant (SV) VCF with allele frequencies (AFs) from large population SV cohorts. Python. <details>
    <summary>Paper</summary>
    Nicholas, Thomas J., Michael J. Cormier, and Aaron R. Quinlan. “Annotation of Structural Variants with Reported Allele Frequencies and Related Metrics from Multiple Datasets Using SVAFotate.” BMC Bioinformatics 23, no. 1 (November 2022): 490. https://doi.org/10.1186/s12859-022-05008-y
</details>

- <a name="dysgu">[dysgu](https://github.com/kcleal/dysgu)</a> - a collection of tools for calling structural variants using short paired-end or long reads (ONT, PacBio). Detects SVs from alignment gaps, discordant and supplementary mappings (a fast consensus sequence algorithm, inspired by the positional de Bruijn graph, followed by remapping of anomalous sequences to discover additional small SVs), generates consensus contigs, classifies events using machine learning (pre-trained on manually curated gold standard), generates confidence score. Outperforms ([svbench](https://github.com/kcleal/svbench) library for benchmarking) [manta](#manta), [delly](#delly), [lumpy](#lumpy), [strelka](#strelka), gatk on GIAB, simulated datasets, fast. Cython, Python. <details>
    <summary>Paper</summary>
    Cleal, Kez, and Duncan M. Baird. “Dysgu: Efficient Structural Variant Calling Using Short or Long Reads.” Nucleic Acids Research 50, no. 9 (May 2022): e53. https://doi.org/10.1093/nar/gkac039
</details>

- <a name="cnvpytor">[CNVpytor](https://github.com/abyzovlab/CNVpytor)</a> - CNV/CNA detection from read depth and SNPs (allelic imbalance). Python implementation of [CNVnator](#cnvnator), faster parsing (pysam), smaller .pytor files (H5). Works on a cloud, in Jupyter notebooks. Visualization using JBrowse. Python. <details>
    <summary>Paper</summary>
    Suvakov, Milovan, Arijit Panda, Colin Diesh, Ian Holmes, and Alexej Abyzov. “CNVpytor: A Tool for Copy Number Variation Detection and Analysis from Read Depth and Allele Imbalance in Whole-Genome Sequencing.” GigaScience 10, no. 11 (November 2021): giab074. https://doi.org/10.1093/gigascience/giab074
</details>

- <a name="gridss">[GRIDSS2](https://github.com/PapenfussLab/gridss)</a> - structural variant caller detecting single breakpoints. Phasing of complex rearrangements. Assembles reads supporting a structural variant using a positional de Bruijn graph. Single breakends are called on soft-clipped reads, reads and assemblies with unmapped or ambiguously mapping mates (Methods). Benchmarked against GRIDSS1, [Manta](#manta), [svaba](#svaba), novobreak on manually curated experimental and simulated data. Input - one or more aligned SAM/BAM. 5 phases: (i) preprocessing, (ii) assembly, (iii) variant calling, (iv) annotation, and (v) somatic filtering. Annotations go into INFO and FORMAT VCF fields. [Quickstart](https://github.com/PapenfussLab/gridss/blob/master/QuickStart.md). Java. <details>
    <summary>Paper</summary>
    Cameron, Daniel L., Jonathan Baber, Charles Shale, Jose Espejo Valle-Inclan, Nicolle Besselink, Arne van Hoeck, Roel Janssen, Edwin Cuppen, Peter Priestley, and Anthony T. Papenfuss. “GRIDSS2: Comprehensive Characterisation of Somatic Structural Variation Using Single Breakend Variants and Structural Variant Phasing.” Genome Biology 22, no. 1 (July 2021): 202. https://doi.org/10.1186/s13059-021-02423-x
</details>

- <a name="samplot">[samplot](https://github.com/ryanlayer/samplot)</a> - Plot structural variant signals from many BAMs and CRAMs. Python. <details>
    <summary>Paper</summary>
    Belyeu, Jonathan R., Murad Chowdhury, Joseph Brown, Brent S. Pedersen, Michael J. Cormier, Aaron R. Quinlan, and Ryan M. Layer. “Samplot: A Platform for Structural Variant Visual Validation and Automated Filtering.” Genome Biology 22, no. 1 (May 2021): 161. https://doi.org/10.1186/s13059-021-02380-5
</details>

- <a name="classifycnv">[ClassifyCNV](https://github.com/Genotek/ClassifyCNV)</a> - clinical annotation of copy-number variants. Input - BED file with DEL/DUP. Output - numeric pathogenicity scores. Python3. <details>
    <summary>Paper</summary>
    Gurbich, Tatiana A., and Valery Vladimirovich Ilinsky. “ClassifyCNV: A Tool for Clinical Annotation of Copy-Number Variants.” Scientific Reports 10, no. 1 (November 2020): 20375. https://doi.org/10.1038/s41598-020-76425-3
</details>

- <a name="jabba">[JaBbA](https://github.com/mskilab-org/JaBbA)</a> - Junction Balance Analysis, builds a genome graph based on junctions and read depth from whole genome sequencing, inferring optimal copy numbers for both vertices (DNA segments) and edges (bonds between segments). It can be used for discovering various patterns of structural variations. <details>
    <summary>Paper</summary>
    Hadi, Kevin, Xiaotong Yao, Julie M. Behr, Aditya Deshpande, Charalampos Xanthopoulakis, Huasong Tian, Sarah Kudman, et al. “Distinct Classes of Complex Structural Variation Uncovered across Thousands of Cancer Genome Graphs.” Cell 183, no. 1 (October 2020): 197–210.e32. https://doi.org/10.1016/j.cell.2020.08.006
</details>

- <a name="hatchet">[HATCHet](https://github.com/raphael-group/hatchet)</a> (Holistic Allele-specific Tumor Copy-number Heterogeneity) is an algorithm that infers allele and clone-specific CNAs and WGDs jointly across multiple tumor samples from the same patient, and that leverages the relationships between clones in these samples. Roff, Conda. <details>
    <summary>Paper</summary>
    Zaccaria, Simone, and Benjamin J. Raphael. “Accurate Quantification of Copy-Number Aberrations and Whole-Genome Duplications in Multi-Sample Tumor Sequencing Data.” Nature Communications 11, no. 1 (September 2020): 4301. https://doi.org/10.1038/s41467-020-17967-y
</details>

- <a name="gnomad-sv">[gnomAD-SV](https://gnomad.broadinstitute.org/)</a> - structural variants from deep WGS, added to [gnomAD](#gnomad) browser. 14,891 genomes, average statistics of SVs in general population. <details>
    <summary>Paper</summary>
    Collins, Ryan L., Harrison Brand, Konrad J. Karczewski, Xuefang Zhao, Jessica Alföldi, Laurent C. Francioli, Amit V. Khera, et al. “A Structural Variation Reference for Medical and Population Genetics.” Nature 581, no. 7809 (May 2020): 444–51. https://doi.org/10.1038/s41586-020-2287-8
</details>

- <a name="shinycnv">[ShinyCNV](https://github.com/gzhmat/ShinyCNV)</a> - a Shiny/R application to view and annotate copy number variations. [Youtube](https://youtu.be/EQrsyyQFHqA) 12 min, Input data text [format](http://penncnv.openbioinformatics.org/en/latest/user-guide/input/). <details>
    <summary>Paper</summary>
    Gu, Zhaohui, and Charles G. Mullighan. “ShinyCNV: A Shiny/R Application to View and Annotate DNA Copy Number Variations.” Bioinformatics 35, no. 1 (January 2019): 126–29. https://doi.org/10.1093/bioinformatics/bty546
</details>

- <a name="svaba">[SvABA](https://github.com/walaj/svaba)</a> - Structural variation and indel detection by local assembly. <details>
    <summary>Paper</summary>
    Wala, Jeremiah A., Pratiti Bandopadhayay, Noah F. Greenwald, Ryan O’Rourke, Ted Sharpe, Chip Stewart, Steve Schumacher, et al. “SvABA: Genome-Wide Detection of Structural Variants and Indels by Local Assembly.” Genome Research 28, no. 4 (April 2018): 581–91. https://doi.org/10.1101/gr.221028.117
</details>

- <a name="survivor">[SURVIVOR](https://github.com/fritzsedlazeck/SURVIVOR/)</a> - Toolset for SV simulation, comparison and filtering. C++. <details>
    <summary>Paper</summary>
    Jeffares, Daniel C., Clemency Jolly, Mimoza Hoti, Doug Speed, Liam Shaw, Charalampos Rallis, Francois Balloux, Christophe Dessimoz, Jürg Bähler, and Fritz J. Sedlazeck. “Transient Structural Variations Have Strong Effects on Quantitative Traits and Reproductive Isolation in Fission Yeast.” Nature Communications 8, no. 1 (January 2017): 14061. https://doi.org/10.1038/ncomms14061
</details>

- <a name="cnvkit">[CNVkit](https://github.com/etal/cnvkit)</a> - capturing CNVs in on-target and off-target genomic regions. Existing tools (CNVer, ExomeCNV, exomeCopy, CONTRA, CoNIFER, ExomeDepth, VarScan2, XHMM, ngCGH, EXCAVATOR, CANOES, PatternCNV, CODEX, [Control-FREEC](#control-freec), cn.MOPS, cnvOffSeq, [CopyWriteR](#copywriter)). Accounts for GC content, mappability. [Examples](https://github.com/etal/cnvkit-examples). Python. <details>
    <summary>Paper</summary>
    Talevich, Eric, A. Hunter Shain, Thomas Botton, and Boris C. Bastian. “CNVkit: Genome-Wide Copy Number Detection and Visualization from Targeted DNA Sequencing.” PLOS Computational Biology 12, no. 4 (April 2016): e1004873. https://doi.org/10.1371/journal.pcbi.1004873
</details>

- <a name="manta">[Manta](https://github.com/Illumina/manta)</a> - SV detection in single- and tumor-normal samples. Parallelized for within-sample performance. Fast, detects more variants of different types. C++, Python. <details>
    <summary>Paper</summary>
    Chen, Xiaoyu, Ole Schulz-Trieglaff, Richard Shaw, Bret Barnes, Felix Schlesinger, Morten Källberg, Anthony J. Cox, Semyon Kruglyak, and Christopher T. Saunders. “Manta: Rapid Detection of Structural Variants and Indels for Germline and Cancer Sequencing Applications.” Bioinformatics 32, no. 8 (April 2016): 1220–22. https://doi.org/10.1093/bioinformatics/btv710
</details>

- <a name="sv-bay">[SV-Bay](https://github.com/BoevaLab/SV-Bay)</a> - structural variant detection, Bayesian, corrects for GC-content and mappability. Uses both normal and abnormal reads, paired-end and depth information. Somatic variants if a normal sample is available. Detailed methods, stats. Compared with GASVPro, [Lumpy](#lumpy), BreakDancer, [DELLY](#delly) on simulated (TGsim) and experimental neuroblastoma datasets. Improves sensitivity and specificity of SV detection, fewer false positives. Reasonably fast. Python, R. <details>
    <summary>Paper</summary>
    Iakovishina, Daria, Isabelle Janoueix-Lerosey, Emmanuel Barillot, Mireille Regnier, and Valentina Boeva. “SV-Bay: Structural Variant Detection in Cancer Genomes Using a Bayesian Approach with Correction for GC-Content and Read Mappability.” Bioinformatics 32, no. 7 (April 2016): 984–92. https://doi.org/10.1093/bioinformatics/btv751
</details>

- <a name="copywriter">[CopywriteR](https://github.com/PeeperLab/CopywriteR)</a> - R package for CNV detection from WES off-target sequences, discarding reads covering capture bait regions and adjacent. Calling peaks with MACS 1.4 and removing reads overlapping peaks. Compared with onTarget CBS (circular binary segmentation), propSeq, EXCAVATOR, higher sensitivity, better than low-coverage WGS, more robust to noise, improves downstream segmentation analysis. Works without reference. Performs well on ChIP-seq data (similarly removing reads in MACS peaks). 20kb bin resolution, bins are filtered, corrected for GC content, mappability, excluding blacklist-overlapping reads. Parallelized. preCopywriteR(), CopywriteR() and plotCNA() functions. BAM files as an input. <details>
    <summary>Paper</summary>
    Kuilman, Thomas, Arno Velds, Kristel Kemper, Marco Ranzani, Lorenzo Bombardelli, Marlous Hoogstraat, Ekaterina Nevedomskaya, et al. “CopywriteR: DNA Copy Number Detection from Off-Target Sequence Data.” Genome Biology 16, no. 1 (February 2015): 49. https://doi.org/10.1186/s13059-015-0617-1
</details>

- <a name="qdnaseq">[QDNAseq](https://bioconductor.org/packages/release/bioc/html/QDNAseq.html)</a> - Quantitative DNA sequencing for chromosomal aberrations. R. <details>
    <summary>Paper</summary>
    Scheinin, Ilari, Daoud Sie, Henrik Bengtsson, Mark A. van de Wiel, Adam B. Olshen, Hinke F. van Thuijl, Hendrik F. van Essen, et al. “DNA Copy Number Analysis of Fresh and Formalin-Fixed Specimens by Shallow Whole-Genome Sequencing with Identification and Exclusion of Problematic Regions in the Genome Assembly.” Genome Research 24, no. 12 (December 2014): 2022–32. https://doi.org/10.1101/gr.175141.114
</details>

- <a name="lumpy">[LUMPY-SV](https://github.com/arq5x/lumpy-sv/)</a> - a general probabilistic framework for structural variant discovery. Integrates multiple signals - read-pair, split-read, read-depth and prior knowledge. Operates on multiple samples. C, C++. <details>
    <summary>Paper</summary>
    Layer, Ryan M., Colby Chiang, Aaron R. Quinlan, and Ira M. Hall. “LUMPY: A Probabilistic Framework for Structural Variant Discovery.” Genome Biology 15, no. 6 (June 2014): R84. https://doi.org/10.1186/gb-2014-15-6-r84
</details>

- <a name="copynumber">[copynumber](https://bioconductor.org/packages/copynumber/)</a> - Segmentation of single- and multi-track copy number data by penalized least squares regression. Similar functionality to [DNAcopy](#dnacopy). R. <details>
    <summary>Paper</summary>
    Nilsen, Gro, Knut Liestøl, Peter Van Loo, Hans Kristian Moen Vollan, Marianne B. Eide, Oscar M. Rueda, Suet-Feung Chin, et al. “Copynumber: Efficient Algorithms for Single- and Multi-Track Copy Number Segmentation.” BMC Genomics 13, no. 1 (November 2012): 591. https://doi.org/10.1186/1471-2164-13-591
</details>

- <a name="delly">[DELLY](https://tobiasrausch.com/delly/)</a> - detection of structural variants, such as CNVs, duplications, inversions, translocations. Paired-end and split-read analysis. C, C++. <details>
    <summary>Paper</summary>
    Rausch, Tobias, Thomas Zichner, Andreas Schlattl, Adrian M. Stütz, Vladimir Benes, and Jan O. Korbel. “DELLY: Structural Variant Discovery by Integrated Paired-End and Split-Read Analysis.” Bioinformatics 28, no. 18 (September 2012): i333–39. https://doi.org/10.1093/bioinformatics/bts378
</details>

- <a name="breakpointer">[Breakpointer](https://github.com/ruping/Breakpointer)</a> - algorithm to locate breakpoints of structural variants from single-end reads produced by next-generation sequencing. <details>
    <summary>Paper</summary>
    Sun, Ruping, Michael I. Love, Tomasz Zemojtel, Anne-Katrin Emde, Ho-Ryun Chung, Martin Vingron, and Stefan A. Haas. “Breakpointer: Using Local Mapping Artifacts to Support Sequence Breakpoint Discovery from Single-End Reads.” Bioinformatics 28, no. 7 (April 2012): 1024–25. https://doi.org/10.1093/bioinformatics/bts064
</details>

- <a name="control-freec">[Control-FREEC](http://boevalab.com/FREEC/)</a> - assess copy number and genotype information in whole genome and exome sequencing data. Corrects for contamination by normal cells and variable sample ploidy. With a matched normal sample, distinguishes somatic from germline events. R. <details>
    <summary>Paper</summary>
    Boeva, Valentina, Tatiana Popova, Kevin Bleakley, Pierre Chiche, Julie Cappo, Gudrun Schleiermacher, Isabelle Janoueix-Lerosey, Olivier Delattre, and Emmanuel Barillot. “Control-FREEC: A Tool for Assessing Copy Number and Allelic Content Using Next-Generation Sequencing Data.” Bioinformatics 28, no. 3 (February 2012): 423–25. https://doi.org/10.1093/bioinformatics/btr670
</details>

- <a name="crest">[CREST](https://www.stjude.org/research/labs/zhang-lab/crest.html)</a> - mapping somatic structural variations in cancer genomes at base-pair resolution. Realignment of soft-clipped subsequences. Compared with BreakDancer, [Pindel](#pindel). Tested on experimental and simulated data, hg18, some SVs experimentally validated. <details>
    <summary>Paper</summary>
    Wang, Jianmin, Charles G. Mullighan, John Easton, Stefan Roberts, Sue L. Heatley, Jing Ma, Michael C. Rusch, et al. “CREST Maps Somatic Structural Variation in Cancer Genomes with Base-Pair Resolution.” Nature Methods 8, no. 8 (August 2011): 652–54. https://doi.org/10.1038/nmeth.1628
</details>

- <a name="cnvnator">[CNVnator](https://github.com/abyzovlab/CNVnator)</a> - CNV using read depth. Bin the genome, mean-shift technique to quantify CNVs. Poor agreement in methods detection. Misses retrotransposon-CNVs but detects >50% other regions missed by other methods. C++, Python. <details>
    <summary>Paper</summary>
    Abyzov, Alexej, Alexander E. Urban, Michael Snyder, and Mark Gerstein. “CNVnator: An Approach to Discover, Genotype, and Characterize Typical and Atypical CNVs from Family and Population Genome Sequencing.” Genome Research 21, no. 6 (June 2011): 974–84. https://doi.org/10.1101/gr.114876.110
</details>

- <a name="dnacopy">[DNAcopy](https://bioconductor.org/packages/DNAcopy/)</a> - DNA copy number data analysis using Circular Binary Segmentation (CBS) algorithm. Input - CHG-like data, regions with comparative copy number values. Smoothing, outlier detection, segmentation using changepoint detection, visualization. R. <details>
    <summary>Paper</summary>
    Venkatraman, E. S., and Adam B. Olshen. “A Faster Circular Binary Segmentation Algorithm for the Analysis of Array CGH Data.” Bioinformatics 23, no. 6 (March 2007): 657–63. https://doi.org/10.1093/bioinformatics/btl646
</details>

- <a name="breakfast">[Breakfast](https://github.com/annalam/breakfast)</a> - software for detecting genomic structural variants from DNA sequencing data.

- [Awesome papers and projects about CNV and SV using NGS data](https://github.com/geocarvalho/sv-cnv-studies) - Relevant studies with Structural Variants and Copy Number Variants in NGS (Genome, Exome and Amplicon Sequencing) pipelines.

- <a name="copycat">[copyCat](https://github.com/chrisamiller/copyCat)</a> - a parallel R package for detecting copy-number alterations from short sequencing reads. To call high-coverage regions. Has downloadable annotations (mappability, GC-content). R.

- <a name="intansv">[intansv](https://github.com/venyao/intansv)</a> - Integrative analysis of structural variations called by different tools. R.

- <a name="smoove">[smoove](https://github.com/brentp/smoove)</a> - structural variant calling and genotyping with existing tools, but, smoothly. Go. Docker.

## Power

- <a name="powereqtl">[powerEQTL](https://bwhbioinfo.shinyapps.io/powerEQTL/)</a> - power analysis for eQTL studies. Includes two models, one-way unbalanced ANOVA (categorical genotypes) and linear regression (additive counting genotypes). Applicable to bulk and scRNA-seq. [Shiny app](https://bwhbioinfo.shinyapps.io/powerEQTL/), [CRAN](https://CRAN.R-project.org/package=powerEQTL). <details>
    <summary>Paper</summary>
    Dong, Xianjun, Xiaoqi Li, Tzuu-Wang Chang, Clemens R. Scherzer, Scott T. Weiss, and Weiliang Qiu. “powerEQTL: An R Package and Shiny Application for Sample Size and Power Calculation of Bulk Tissue and Single-Cell eQTL Analysis.” Bioinformatics 37, no. 22 (November 2021): 4269–71. https://doi.org/10.1093/bioinformatics/btab385
</details>

- <a name="seqpower">[SEQPower](https://github.com/gaow/SEQPower)</a> - GWAS power analysis for case/control and quantitative studies, rare variants. Shell, binary. <details>
    <summary>Paper</summary>
    Wang, Gao T., Biao Li, Regie P. Lyn Santos-Cortez, Bo Peng, and Suzanne M. Leal. “Power Analysis and Sample Size Estimation for Sequence-Based Association Studies.” Bioinformatics 30, no. 16 (August 2014): 2377–78. https://doi.org/10.1093/bioinformatics/btu296
</details>

- <a name="gas-power-calculator">[Genetic Association Study (GAS) Power Calculator](http://csg.sph.umich.edu/abecasis/gas_power_calculator/index.html)</a> - online tool to compute statistical power for large one-stage genetic association studies. The underlying method is derived from the CaTS power calculator for two-stage association studies (2006). <details>
    <summary>Paper</summary>
    Skol, Andrew D., Laura J. Scott, Gonçalo R. Abecasis, and Michael Boehnke. “Joint Analysis Is More Efficient than Replication-Based Analysis for Two-Stage Genome-Wide Association Studies.” Nature Genetics 38, no. 2 (February 2006): 209–13. https://doi.org/10.1038/ng1706
</details>

- <a name="geneticsdesign">[GeneticsDesign](https://www.bioconductor.org/packages/release/bioc/html/GeneticsDesign.html)</a> - GWAS power analysis, functions for designing genetics studies. R.

## Miscellaneous

- <a name="genomepy">[genomepy](https://github.com/vanheeringen-lab/genomepy)</a> - Download genomes the easy way. Python. <details>
    <summary>Paper</summary>
    Frölich, Siebren, Maarten van der Sande, Tilman Schäfers, and Simon J. van Heeringen. “genomepy: Genes and Genomes at Your Fingertips.” Bioinformatics 39, no. 3 (March 2023): btad119. https://doi.org/10.1093/bioinformatics/btad119
</details>

- [Consensus ICGC SNV](https://www.synapse.org/#!Synapse:syn7357330) - The set of somatically acquired SNVs and indels across PCAWG tumour samples. Variant calls were generated by three pipelines run independently on each sample, with subsequent merging into a consensus set of high-quality calls. <details>
    <summary>Paper</summary>
    ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. “Pan-Cancer Analysis of Whole Genomes.” Nature 578, no. 7793 (February 2020): 82–93. https://doi.org/10.1038/s41586-020-1969-6
</details>

- [Consensus ICGC CNA](https://www.synapse.org/#!Synapse:syn8042988) - Somatically acquired copy number alterations across PCAWG tumour samples. Variant calls were generated by three pipelines run independently on each sample, with subsequent merging into a consensus set of high-quality calls. <details>
    <summary>Paper</summary>
    ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium. “Pan-Cancer Analysis of Whole Genomes.” Nature 578, no. 7793 (February 2020): 82–93. https://doi.org/10.1038/s41586-020-1969-6
</details>

- <a name="refgenie">[refGenie](http://refgenie.databio.org/en/latest/)</a> - reference genome manager. Python. <details>
    <summary>Paper</summary>
    Stolarczyk, Michał, Vincent P. Reuter, Jason P. Smith, Neal E. Magee, and Nathan C. Sheffield. “Refgenie: A Reference Genome Resource Manager.” GigaScience 9, no. 2 (February 2020): giz149. https://doi.org/10.1093/gigascience/giz149
</details>

- <a name="chromeister">[chromeister](https://github.com/estebanpw/chromeister)</a> - An ultra fast, heuristic approach to detect conserved signals in extremely large pairwise genome comparisons (dot-plot). C, R, shell. <details>
    <summary>Paper</summary>
    Pérez-Wohlfeil, Esteban, Sergio Diaz-del-Pino, and Oswaldo Trelles. “Ultra-Fast Genome Comparison for Large-Scale Genomic Experiments.” Scientific Reports 9, no. 1 (July 2019): 10274. https://doi.org/10.1038/s41598-019-46773-w
</details>

- <a name="ngscheckmate">[NGSCheckMate](https://github.com/parklab/NGSCheckMate)</a> - QC, sample swap check. See also [somalier](#somalier). <details>
    <summary>Paper</summary>
    Lee, Sejoon, Soohyun Lee, Scott Ouellette, Woong-Yang Park, Eunjung A. Lee, and Peter J. Park. “NGSCheckMate: Software for Validating Sample Identity in Next-Generation Sequencing Studies within and across Data Types.” Nucleic Acids Research 45, no. 11 (June 2017): e103. https://doi.org/10.1093/nar/gkx193
</details>

- <a name="snphylo">[SNPhylo](https://github.com/thlee/SNPhylo)</a> - A pipeline to generate a phylogenetic tree from huge SNP data. R, shell. <details>
    <summary>Paper</summary>
    Lee, Tae-Ho, Hui Guo, Xiyin Wang, Changsoo Kim, and Andrew H. Paterson. “SNPhylo: A Pipeline to Construct a Phylogenetic Tree from Huge SNP Data.” BMC Genomics 15, no. 1 (February 2014): 162. https://doi.org/10.1186/1471-2164-15-162
</details>

- [awesome-genetics](https://github.com/plashchynski/awesome-genetics) - A curated list of awesome personal genomics software, libraries, and educational resources.

- [DNA-seq-analysis](https://github.com/crazyhottommy/DNA-seq-analysis) - DNA sequencing analysis notes from Ming Tang.

- <a name="gggenomes">[gggenomes](https://github.com/thackl/gggenomes)</a> - A grammar of graphics for comparative genomics. R. [Website](https://thackl.github.io/gggenomes/).

- [HumGen2024R](https://github.com/jeffreyblanchard/HumGen2024R) - R-based Human Genome Analysis course, tutorials and code. [Web](https://jeffreyblanchard.github.io/HumGen2024R/).

- [popgen-notes](https://github.com/cooplab/popgen-notes) - Population genetics notes, by Graham Coop. [PDF](https://github.com/cooplab/popgen-notes/releases), [R demo code](https://github.com/cooplab/Popgen_teaching_code/).
