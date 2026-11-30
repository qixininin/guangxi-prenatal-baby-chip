# Identify variants associated with genetic principal components

# EigenGWAS ----
# PC1
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --glm allow-no-covars \
       --pheno guangxi.tiantanimpute.rsq0.4.qc2.prune01.eigenvec \
       --pheno-name PC1-PC20 \
       --out guangxi.tiantanimpute.rsq0.4.qc2

# Lead SNP dosages ----
plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.pc1.hg38.snp \
       --recode A \
       --out starsnp.pc1.hg38

plink2 --bfile guangxi.tiantanimpute.rsq0.4.qc2 \
       --extract starsnp.pc3.hg38.snp \
       --recode A \
       --out starsnp.pc3.hg38
