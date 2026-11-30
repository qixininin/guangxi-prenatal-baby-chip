# Identify variants associated with the regional proportion of molecularly confirmed thalassemia diagnoses.

# Regional sample selection, PCA and GWAS ----
# Keep individuals with city nid
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --keep 000_pheno_thalassemia_city_prevalence.txt \
       --make-bed --out guangxi.tiantanimpute.rsq0.4.thalassemia

nohup gear --maf 0 --me --bfile guangxi.tiantanimpute.rsq0.4.thalassemia --iter 100 --threads 20 --out guangxi.tiantanimpute.rsq0.4.thalassemia &

# LD pruning and PCA
plink2 --bfile guangxi.tiantanimpute.rsq0.4.thalassemia  --indep-pairwise 50 5 0.1 --out guangxi.tiantanimpute.rsq0.4.thalassemia
plink --bfile guangxi.tiantanimpute.rsq0.4.thalassemia --extract guangxi.tiantanimpute.rsq0.4.thalassemia.prune.in --make-bed --out guangxi.tiantanimpute.rsq0.4.thalassemia.prune01
gear --maf 0 --me --bfile guangxi.tiantanimpute.rsq0.4.thalassemia.prune01 --iter 100 --threads 20 --out guangxi.tiantanimpute.rsq0.4.thalassemia.prune01
plink2 --bfile guangxi.tiantanimpute.rsq0.4.thalassemia.prune01 --pca approx 20 --out guangxi.tiantanimpute.rsq0.4.thalassemia.prune01

# GWAS-no-grm
plink2 --bfile guangxi.tiantanimpute.rsq0.4.thalassemia \
       --pheno 000_pheno_thalassemia_city_prevalence.txt \
       --covar guangxi.tiantanimpute.rsq0.4.thalassemia.prune01.eigenvec \
       --covar-name PC1-PC20 \
       --glm no-firth hide-covar \
       --out guangxi.tiantanimpute.rsq0.4.thalassemia

# Lead SNP dosages ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.prevalence.hg38.snp \
       --recode A \
       --out starsnp.prevalence.hg38
