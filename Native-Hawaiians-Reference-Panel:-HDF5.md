Description: Reference Panel Building
Author: Eunice Lee
Date: 8/21/2025

### Part I. Quality Control of Genotype Data

* Genotype: Subset of TOPMed Imputed Data for META and GDA participants (n=500) 
* Filtering: 
  1). Select non-ambiguous HapMap3 SNPs 
  2). High quality or high imputation accuracy (imputation INFO >0.8)
  3). Minor allele frequency >1%
  4). Filter multiallelic variants
  5). Liftover from hg38 to hg19 
  6). Filter alleles not found in global reference


Select non-ambiguous HapMap3 SNPs first (n=1297432). 

```
bcftools view -i 'ID=@snps.txt' /project/elee4754_1222/bldinh/post_disk_failure/merged_imputed_vcfs/merged.megaandgda.imputed.chr$SLURM_ARRAY_TASK_ID.vcf.gz -o /project/elee4754_1222/LD_NH/filtered_vcf/filtered.chr$SLURM_ARRAY_TASK_ID.vcf.gz

tabix /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.chr$SLURM_ARRAY_TASK_ID.vcf.gz
```

Select the variants with high imputation accuracy, subset random 500 Native Hawaiians, filter multiallelic variants, filter variants with MAF < 0.01, clean VCF files.

```
bcftools filter -i 'INFO/R2 > 0.8' /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.chr$SLURM_ARRAY_TASK_ID.vcf.gz -Oz -o /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.chr$SLURM_ARRAY_TASK_ID.vcf.gz

bcftools view -S /project/elee4754_1222/BridgePRS-main/data/nh_ld/mec_sample.txt /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.chr$SLURM_ARRAY_TASK_ID.vcf.gz -Oz -o /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.chr$SLURM_ARRAY_TASK_ID.vcf.gz

bcftools norm -d both /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.chr$SLURM_ARRAY_TASK_ID.vcf.gz > /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.biallelic.chr$SLURM_ARRAY_TASK_ID.vcf.gz

bcftools view -i 'MAF > 0.01' /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.biallelic.chr$SLURM_ARRAY_TASK_ID.vcf.gz -Ov -o /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf.gz

bcftools annotate -x FORMAT,INFO /project2/elee4754_1222/reference_panel_poly/vcf_filtered/filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf.gz > /project2/elee4754_1222/reference_panel_poly/vcf_filtered/cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf

bgzip /project2/elee4754_1222/reference_panel_poly/vcf_filtered/cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf
```

LiftOver from hg38 to hg19 using CrossMap and convert VCF to plink files

```
#CrossMap.py vcf hg38ToHg19.over.chain.gz /project2/elee4754_1222/reference_panel_poly/vcf_filtered/cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf.gz Homo_sapiens_assembly19.fasta /project2/elee4754_1222/reference_panel_poly/vcf_filtered/hg19.cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf

#bgzip /project2/elee4754_1222/reference_panel_poly/vcf_filtered/hg19.cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf

#plink --vcf /project2/elee4754_1222/reference_panel_poly/vcf_filtered/hg19.cleaned.filtered.rsq.500.biallelic.maf.chr$SLURM_ARRAY_TASK_ID.vcf.gz --make-bed --out /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/chr$SLURM_ARRAY_TASK_ID
```

Extra filtering in subset of 500 individuals,
```
#plink --bfile /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/chr$SLURM_ARRAY_TASK_ID --make-bed --exclude /project/elee4754_1222/LD_NH/filtered_vcf/multiallelic_snps.txt --out /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/snps_only/chr$SLURM_ARRAY_TASK_ID

#plink --bfile /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/snps_only/chr$SLURM_ARRAY_TASK_ID --make-bed --maf 0.01 --out /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/maf0.01/chr$SLURM_ARRAY_TASK_ID

```

Additional filtering of alleles not found in the global reference panel. Intersect between the global reference panel, GWAS (POLY), and bim (POLY) and save the list of matching SNPs.

```
plink --bfile /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/maf0.01/chr$SLURM_ARRAY_TASK_ID --make-bed --extract /project/elee4754_1222/LD_NH/filtered_vcf/ref_snps/poly.referece.snps.txt --out /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/filtered/chr$SLURM_ARRAY_TASK_ID

```


* Calculate LD matrix for each block using PLINK and extract the MAF information 
* LD Blocks: predefined LD blocks of EAS population download from (http://bitbucket.org/nygcresearch/ldetect-data; AFR: 2,582 blocks; ASN: 1,445 blocks; EUR: 1,703 blocks)

```
plink --bfile /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/filtered/chr$SLURM_ARRAY_TASK_ID --chr $SLURM_ARRAY_TASK_ID --r --matrix --write-snplist --out /project/elee4754_1222/LD_NH/filtered_vcf/ld_matrices/chr$SLURM_ARRAY_TASK_ID

plink --bfile /project/elee4754_1222/LD_NH/filtered_vcf/bfile_hg19/filtered/chr$SLURM_ARRAY_TASK_ID --freq --out /project/elee4754_1222/LD_NH/filtered_vcf/snps_only/sub500/maf0.01/chr$SLURM_ARRAY_TASK_ID

```

### Part II. Save LD matrices into HDF5 format




