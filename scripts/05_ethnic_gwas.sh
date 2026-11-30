# Identify variants that differ between Han and Zhuang participants

# Han and Zhuang ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --covar guangxi.tiantanimpute.rsq0.4.qc2.prune01.eigenvec \
       --covar-name PC1-PC10 \
       --glm no-firth hide-covar \
       --pheno 000_iid_ethnicity_Han_Zhuang.phe \
       --out guangxi.tiantanimpute.rsq0.4.qc2.HZ.10PC

# Lead SNP dosages ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.hz.hg38.snp \
       --recode A \
       --out starsnp.hz.hg38
