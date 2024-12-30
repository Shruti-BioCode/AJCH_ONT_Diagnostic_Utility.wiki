### Work flow for analysing splice variants

Step 1: Create Reference (Here we use 50bp of exon-intron juction)

```bash script

# Select RefSeq from primary chromosomes 
awk '{if($1~/chr/){if($1!~/_/){print $0}} else{print $0}}' hg19.ncbiRefSeq.gtf >hg19.ncbiRefSeq.primaryChr.gtf

# Make Bed file of 50bp from exon towards intron.
awk '{OFS="\t"; if($3!~/CDS/ && $3!~/transcript/){lst=($4-50); lend=$4; rtst=$5; rtend=($5+50); print $1,lst,lend; print $1,rtst,rtend}}' hg19.ncbiRefSeq.primaryChr.gtf >hg19.ncbiRefSeq.primaryChr.slop50.bed

```

STEP 2: Run SpliceAi on called variant vcf file
```bash script
# optional to reduce the time for analysing the SNP, use bcf tools to already filter for mapping/genotype/base quality 
bcftools view  -i "FMT/DP>=10 & FMT/GQ>=10 & QUAL>=10" path/to/input_variant_vcf |  intersectBed -a stdin -b hg19.ncbiRefSeq.primaryChr.slop50.bed -header -wa -u >input_vcf

# Run splice Ai
OMP_NUM_THREADS=3 spliceai -I path/to/input_variant_vcf -O path/to/output_vcf_file -R path/to/reference_geneome -A hg19.ncbiRefSeq.primaryChr.gtf

```

STEP 3: Filter Splice Variants based on annotation, mapping/genotype/base quality
```Rscript

source("Rscripts/utility.R")

# file_pattern = regular expression for name of the file to be used
splice_variants_results = analyse_splicing_variants(files_dir=path/to/input_directory, file_pattern=pattern_of_file_name, outdir=path/to/output_directory, outfile_prefix="splice", annotation_data=annotationData, splice_th=0.7, ptrans_th=95, gq_th=10, dp_th=30, qual_th=10 )
```