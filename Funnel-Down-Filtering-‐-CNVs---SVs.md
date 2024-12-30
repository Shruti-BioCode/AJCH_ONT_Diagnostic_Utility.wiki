### Workflow for analysing SVs & CNVs

Step 1: SV/CNV calling

```bash script
# CuteSV: calling SV
cuteSV path/to/bamfile path/to/reference output_vcf_file_name path/to/output/directory --max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3 --genotype

#Epi2Me (sniffles): calling SV
nextflow run wf-human-variation-master --sv --bam path/to/bamfile --ref path/to/reference --sample_name samplename --out_dir path/to/output/directory 

# Epi2Me (qdnaseq): CNV call
nextflow run wf-human-variation-master --cnv --bam path/to/bamfile --ref path/to/reference --sample_name samplename --out_dir path/to/output/directory --bin_size 5 

```

Step 2: annotating the calls

```bash script
##### AnnotSV: Annotating SVs 
# sorting vcf files
java -jar picard.jar SortVcf I=path/to/sv_vcf O=path/to/sorted_sv_vcf

# Modify VCF file: BNDs are reported only one time with one breakpoint, AnnotSV annotates only for the one end, so, we modify vcf to report both ends as different row and annotate with AnnotSV
awk -F '\t' '{OFS="\t"; if($1!~/_/ && $5!~/_/){print $0; if($3~/BND/){ brb=$5; gsub(".*chr","chr",brb); gsub("\\[.*|\\].*","",brb); split(brb,pos,":"); $5="N]"$1":"$2; $1=pos[1]; $2=pos[2]; $3=$3":M"; print $0}}}' path/to/sorted_sv_vcf >path/to/updated_sorted_sv_vcf

# run AnnotSV:
$AnnotSV -SVinputFile path/to/updated_sorted_sv_vcf -outputFile path/to/annotated_sv_vcf -genomeBuild $genomeBuild -SVminSize 1

# convert to tab-delimited format, with original information in case of BNDs 
java -jar GenomeAnalysisTK.jar -T VariantsToTable -V path/to/sorted_sv_vcf -o path/to/sorted_sv_textfile -R path/to/reference -F CHROM -F POS -F ID -F REF -F ALT -F QUAL -F FILTER -F SVTYPE -F SVLEN -F RE -F CILEN -F CIPOS -F AF -F CHR2 -F PRECISE -F IMPRECISE -raw

# adding vcf info as column 
awk -F '\t' -v sn=${of} 'FNR==NR {if($1!~/_/ && $5!~/_/){svs[$3]=$10"\t"$11"\t"$12"\t"$13"\t"$14"\t"$15"\t"$16;} next}{OFS="\t"; if($8~/BND/){gsub(":M","",$8)} if($8 in svs){ if($7=="NULL"){$7=sn}; print $0,svs[$8]}}' path/to/sorted_sv_textfile path/to/annotated_sv_vcf.tsv >path/to/output_directory/annotated_cutesv.tsv


##### ClassifyCNV: Annotaing CNVs
# create bed file 
awk '{OFS="\t"; if($0!~/^#/){svtype=$0; end=$0; gsub(".*SVTYPE=|;.*","",svtype); gsub(".*END=|;.*","",end); print "chr"$1,$2,end,svtype}}' cnv_vcf_file >cnv.bed

# run ClassifyCNV
python3 ClassifyCNV --infile cnv.bed --GenomeBuild $genomeBuild --outdir path/to/cnv_outdir

# create annotated file
head path/to/cnv_outdir/Scoresheet.txt -n 1 | awk '{OFS="\t"; print $0,"BINS\tSCORE\tLOG2CNT\tGT"}' >path/to/cnv_outdir/annotated_file.txt
awk 'FNR==NR{ids[$2"\t"$3]=$0; next;} {OFS="\t"; end=$8; bins=$8; score=$8; log2cnt=$8; gsub(".*END=|;.*","",end); gsub(".*BINS=|;.*","",bin); gsub(".*SCORE=|;.*","",score); gsub(".*LOG2CNT=|;.*","",log2cnt); gids="chr"$1"\t"$2; if(gids in ids){print ids[gids],bin,score,log2cnt,$10}}' path/to/cnv_outdir/Scoresheet.txt cnv_vcf_file >>path/to/cnv_outdir/annotated_file.txt

```

Step 3: "Funnel Down": Filtering CNVs/SVs 

```Rscript

# source the rscript utility.R in the repository to get the annotations and the functions to be used for analysis
source("Rscripts/utility.R")

# read the annotated files, pattern is same as in fread
cnvs_svs_data = read_SV_CNV_files(datadir = path/to/input/directory, pattern = file_pattern)

# add filtering annotations, method: (QDNAseq, sniffles, cuteSV)
annotated_cnvs_svs_data = add_CNV_SV_filtering_annotation(full_data = cnvs_svs_data, method = method_used_for_calling)

# get statistics on SVs/CNVs selected in each step of funnel down method, method: (QDNAseq, sniffles, cuteSV)
summary_statistics = get_CNV_SV_stats(full_data = annotated_cnvs_svs_data, Method = method_used_for_calling)

```