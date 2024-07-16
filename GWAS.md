# Genome-Wide Association Studies (GWAS) Pipeline

Authors: Eunice Lee

 ### Part I. Preprocessing of genotype and phenotype data
 #### a. Quality control of genotype data (array, sequenced, imputed data)
|  Command     |       Description        |
|--------------|--------------------------|
|  --geno      |                          |
|  --mind      |                          |
|  --maf       |                          |
|  --hwe       |                          |
|  --genome    |                          |
|  --snps-only |                          |
|  --extract   |                          |
|  --recode A  |                          |

For this pipeline, it is expected that you are able to open up the terminal (linux environment) and execute the codes below.

First, let's set the directory of where your genotype data is stored. For this tutorial, we are going to use Taiwan Biobank data. You can use your genotype data in either VCF or plink format. We are using plink data format in this tutorial.

Genotype: Taiwan Biobank
Phenotype: Type 2 Diabetes 
Covariates: age, sex, first 10 principle components

cd {your_data_directory}

```
cd /project/elee4754_1222/gwas_mec/NH/merged/plink_format
```

If your data is in vcf format, you can convert VCF to plink format. You can find more information regarding submitting a slurm job converting all autosome VCFs to plink format (bed/bim/fam files) under Slurm wiki.

```
module load bcftools
PLINK=/project/chia657_28/programs/plink/plink1.90/plink

$PLINK --vcf chr1.vcf.gz --make-bed --out output_directory/chr1

```

Let's perform quality control of genotype data. For the purpose of learning, let's conduct QC on chromosome 22 first. When you run each QC step, take a look at the log information generated.

```
plink --bfile chr22 --geno 0.05 --mac 1 --make-bed --out chr22_geno
plink --bfile chr22_geno --mind 0.05 --make-bed --out chr22_mind
plink --bfile chr22_mind --maf 0.01 --make-bed --out chr22_maf
plink --bfile chr22_maf --hwe 0.0001 --make-bed --out chr22_hwe
plink --bfile chr22_hwe --genome --min 0.025 --make-bed --out chr22_genome
plink --bfile chr22_genome --snps-only --make-bed --out chr22_no_indel 
plink --bfile chr22_no_indel --recode A --out chr22_no_indel_recode # this is for the analysis outside of plink later

```

Let's perform quality control for all autosomes (chr1 to chr22).

```
for i in {1..22};do plink --bfile megagda.chr$i --geno 0.05 --mac 1 --mind 0.05 --maf 0.01 --hwe 0.0001 --genome --min 0.025 --snps-only --make-bed --out qced.megagda.chr$i; done

```


 #### b. Select covariates and combine them with phenotype, PCs (or global ancestry)

 ### Part II. Association test and downstream analalysis
 #### c. Conduct GWAS for common variants

We are going to conduct genome-wide association tests for a binary phenotype in plink. 

```
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.snps --logistic --pheno pheno_anyT2D_nh_all.txt --covar covariates_anyT2D_nh_all.txt --allow-no-sex --ci 0.95 --out /project/elee4754_1222/gwas_mec/gwas_T2D/gwas.t2d.snps

```
#### d. Create Manhattan plots 

#### e. CODA: compute effective number of tests


