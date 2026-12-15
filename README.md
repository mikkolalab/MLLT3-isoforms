# MLLT3-isoforms
Generation and expansion of transplantable human hematopoietic stem cells (HSC) in culture has been hampered by the difficulty of controlling  transitions between different HSC states without losing stem cell identity. Previous studies showed that MLLT3 can promote human HSC expansion in culture.  We hereby document that the function of the full length MLLT3 (MLLT3-L) is modulated by a short isoform (MLLT3-S) that is transcribed from a downstream TSS and lacks the chromatin binding YEATS domain. Unlike MLLT3-L, MLLT3-S did not promote HSC expansion. Nevertheless,  HSCs deficient for either isoform engrafted poorly in immunodeficient mice. Knockdown and overexpression studies revealed opposing effects for MLLT3 isoforms in controlling HSC regulatory programs, including HSC transcription, protein synthesis, oxidative phosphorylation and splicing. While MLLT3-L is expressed during HSC specification, MLLT3-S is induced after HSC emergence and upregulated in fetal liver HSCs, where it suppresses the pro-proliferative fetal gene IGFBP2. Together, MLLT3 isoforms create a stemness operating system that facilitates HSC transitions between expansion and maintenance modes.
All scripts and processed data from this paper could be found at the box directory: https://ucla.box.com/s/9oq50ise3q5nmrlqug68jw8p0xh32m9e

# Bulk RNA sequencing
All scripts and processed data related with Bulk RNA-sequencing data in this paper could be found at the sub-directory "Bulk RNA-sequencing": https://ucla.box.com/s/eud3sr6sqk28qbu4pch1o0bravkeqz98
There are: 1. scripts to generate salmon index (salmon_index.sh) and to perform salmon quantification (salmon_quant.sh); 2. output of salmon quantification (salmon_output); 3. scripts and figures to visulize salmon quantification (quantification); 4. a mapping table to indicate which samples are included in set1, set2, and set4 (set_to_fastq.xlsx).

# 3' Single cell RNA sequencing
The aggreated 3' single cell RNA sequencing Seurat object can be found at the sub-directory "Single-cell RNA sequencing/Seurat object":
https://ucla.box.com/s/6cm7wo6upxy4qlsocs54odw6bw7fuy1s

The scripts used to analyzed the data and generate the figures can be found at the sub-directory "Single-cell RNA sequencing/scripts":
https://ucla.box.com/s/9f9fcnlz5ocplakntm5euojo5f47otvq

# 5' Single cell RNA sequencing
The aggreated 5' single cell RNA sequencing Seurat object can be found at the sub-directory "5'scRNAseq/seurat_object":
[https://ucla.box.com/s/6cm7wo6upxy4qlsocs54odw6bw7fuy1s](https://ucla.box.com/s/bjhlx9mx27yl0q9ildh2wn3r0rdofsz1)

For standard alignment results, refer to the RNA assay. For alignment results generated using the customized GTF file located in "5'scRNAseq/customized_gtf/refdata-gex-GRCh38-2020-A_modified_MLLT3", refer to the sr_alignwithV32_MLLT3_iso assay.

The scripts used to analyzed the data and generate the figures can be found at sub-directory "5'scRNAseq/scripts":
[https://ucla.box.com/s/6cm7wo6upxy4qlsocs54odw6bw7fuy1s](https://ucla.box.com/s/bjhlx9mx27yl0q9ildh2wn3r0rdofsz1)

# PacBio Iso-seq
All scripts and processed data related with PacBio Iso-seq data in this paper could be found at the sub-directory "PacBio Iso-seq": https://ucla.box.com/s/lq3vhki2661kn9d1iol22qrnks8fxqg2

Scripts and processed data related with isoform quantification could be found at "PacBio Iso-seq/Isoform_quantification": https://ucla.box.com/s/zdvife2q56kobnuexdfywfftuzw75aqp. 
There are: 1. raw iso-seq data of one cord blood sample and one fetal liver sample (raw data); 2.scripts to perform adapter removement, polyA and chimeric reads elimination, alignment (s0.raw_read_processing.smk); 3.scripts to perform non-canonical splice junctions correction(s1.process_sams.smk), scripts to perform annotation, novel isoform identification, filteration, and quantification (s2.talon_pipeline.smk, s3.talon_filter.smk); 4. TPM per transript (combined_filt_talon_abundance_filtered.tsv)

Scripts and processed data related with open reading frame could be found at "PacBio Iso-seq/Open_reading_frame_prediction": https://ucla.box.com/s/p0bpykd2jn48lgonuk0dk1bo9bbelccu
There are: 1. Scripts to find open reading frames (subset.sh and find_ORFs.cds.py); 2. Open reading frame predictions with different cutoffs and gene assemblies (custom_gtfs).

Scripts related transcript structure and abundance visulization could be found at "PacBio Iso-seq/Transcripts_plot": : https://ucla.box.com/s/3bhifp2avp8mwqt93hyxfojiv57ps1ln

# ONT scRNA long read sequencing
Selected Next GEM Single Cell 5' v2 (FL8 and 16 wks) and 5′ GEM-X v3 (FL11 and 20 wks, CB) single-cell cDNA libraries were subjected to Oxford Nanopore long-read sequencing to resolve MLLT3 transcript isoforms. To increase the accuracy of the isoform assignment and the identification of MLLT3-S2, we first incorporated characteristic exon annotation of MLLT3-S2 into the GENCODE v44 GTF file.The customized GTF file can be found here: https://ucla.box.com/s/rggmni1u7q9wswk8cun7niphpdxkwlhc

The BAM files generated using the EPI2ME workflow were then used as input for a custom Python script to reassign sequencing reads to annotated MLLT3 isoforms using the customized GTF annotation. 

the scripts can be found here：

the MLLT3 isoform assignment results can be found here：
[https://ucla.box.com/s/bsifqr744wtc6d5jjsslqea14dtnb90l](https://ucla.box.com/s/228swz5g6w9rgthvzsudbsjvelhgbnj1)

Based on the single-cell-level isoform assignments, we matched the assigned reads to individual cells using their corresponding cell barcodes and incorporated the resulting isoform count matrix as a separate assay in the Seurat object (assay name: lr_MLLT3_iso_manual_assignment). The original dimensional reductions derived from the short-read analysis were retained. This additional assay was then used to visualize and quantify the expression of different MLLT3 isoforms across tissues and cell types. The corresponding scripts are available here: https://ucla.box.com/s/zu5ewj97bg5d3lv6po30qkafmhailvgw
