# Identify variants associated with maternal alpha and beta thalassemia diagnoses.
# Calculate regional LD for fine mapping.

# Maternal alpha and beta thalassemia ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 --pheno mom_thalassemia.phe --covar guangxi.tiantanimpute.rsq0.4.qc2.prune01.eigenvec --covar-name PC1-PC10 --glm no-firth hide-covar --out guangxi.tiantanimpute.rsq0.4.qc2

# Regional LD for fine mapping ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 --chr 16 --from-bp 1 --to-bp 661244 --make-bed --out  alpha.region
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 --chr 11 --from-bp 4839447 --to-bp 5839447 --make-bed --out  beta.region
plink --bfile alpha.region --r square --out alpha.region
plink --bfile beta.region  --r square --out beta.region

# Lead SNP dosages ----
plink --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.alpha.hg38.snp \
       --recode A \
       --out starsnp.alpha.hg38

plink --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.beta.hg38.snp \
       --recode A \
       --out starsnp.beta.hg38
