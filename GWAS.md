# Genome-Wide Association Studies (GWAS) Pipeline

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

For this pipeline, it is expected that you are able to open the terminal in linux environment and execute the codes below in different programming languages.

First, let's set the directory of where your genotype data is store. For this tutorial, we are going to use Taiwan Biobank data in plink format.

```
cd /project/elee4754_1222/gwas_mec/NH/merged/plink_format
```

If your data is in vcf format, these are the example script that can be used to convert VCF to plink format.

```
module load bcftools

MEM=9900
PLINK=/project/chia657_28/programs/plink/plink1.90/plink
VCF=/project/elee4754_1222/nh_imputed_data/merged_meta_imputed_vcfs/merged.megaandgda.meta.imputed.chr$SLURM_ARRAY_TASK_ID.vcf.gz
OUTPUTDIR=/project/elee4754_1222/gwas_mec/NH/merged/plink_format
PLINKOUTPUTPREFIX=megagda.chr$SLURM_ARRAY_TASK_ID

$PLINK --vcf "$VCF" --make-bed --out $OUTPUTDIR/"$PLINKOUTPUTPREFIX" --memory $MEM

```

Let's perform quality control of genotype data.

```
plink --bfile megagda_allchr --geno 0.05 --mac 1 --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.geno
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.geno --mind 0.05 --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.mind
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.mind --maf 0.01 --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.maf
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.maf --hwe 0.0001 --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchrhwe
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.hwe --genome --min 0.025 --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.genome
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.genome --snps-only --make-bed --out /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.snps 
plink --bfile /project/elee4754_1222/gwas_mec/qc_imputed_data/megagda_allchr.snps --recode A --out /project/elee4754_1222/gwas_mec/qc_imputed_data/recode_megagda_allchr.snps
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


