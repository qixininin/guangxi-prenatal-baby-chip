# Characterize population structure.

# Guangxi PCA ----
plink2 --bfile Guangxi.qc2.prune01 --pca approx 20 --out Guangxi.qc2.prune01
plink --bfile Guangxi.qc2.prune01 --ibc --out Guangxi.qc2.prune01

# Global reference PCA ----
plink2 --bfile 1KG-global --maf 0.01 --hwe 1e-7 --make-bed --out 1KG-global.qc
plink --bfile Guangxi.qc2 --bmerge 1KG-global.qc --out global_merge_check
plink --bfile Guangxi.qc2 --exclude global_merge_check.missnp --make-bed --out Guangxi.qc2.check
plink --bfile 1KG-global.qc --exclude global_merge_check.missnp --make-bed --out 1KG-global.qc.check
plink --bfile Guangxi.qc2.check --bmerge 1KG-global.qc.check --make-bed --out Guangxi.qc2_global_merge
plink --bfile Guangxi.qc2_global_merge --geno 0.01 --make-bed --out Guangxi.qc2_global_merge
plink --bfile Guangxi.qc2_global_merge --indep-pairwise 50 5 0.1 --out Guangxi.qc2_global_merge
plink --bfile Guangxi.qc2_global_merge --extract Guangxi.qc2_global_merge.prune.in --make-bed --out Guangxi.qc2_global_merge.prune01
nohup plink2 --bfile Guangxi.qc2_global_merge.prune01 --pca approx 10 --out Guangxi.qc2_global_merge.prune01 &

# East Asian reference PCA ----
plink2 --bfile 1KG-asian --maf 0.01 --hwe 1e-7 --make-bed --out 1KG-asian.qc
plink --bfile Guangxi.qc2 --bmerge 1KG-asian.qc --out asian_merge_check
plink --bfile Guangxi.qc2 --exclude asian_merge_check.missnp --make-bed --out Guangxi.qc2.check
plink --bfile 1KG-asian.qc --exclude asian_merge_check.missnp --make-bed --out 1KG-asian.qc.check
plink --bfile Guangxi.qc2.check --bmerge 1KG-asian.qc.check --make-bed --out Guangxi.qc2_asian_merge
plink --bfile Guangxi.qc2_asian_merge --geno 0.01 --make-bed --out Guangxi.qc2_asian_merge
plink --bfile Guangxi.qc2_asian_merge --indep-pairwise 50 5 0.1 --out Guangxi.qc2_asian_merge
plink --bfile Guangxi.qc2_asian_merge --extract Guangxi.qc2_asian_merge.prune.in --make-bed --out Guangxi.qc2_asian_merge.prune01
nohup plink2 --bfile Guangxi.qc2_asian_merge.prune01 --pca approx 20 --out Guangxi.qc2_asian_merge.prune01 &

# fStructure population frequencies ----
plink --bfile Guangxi.qc2_asian_merge --keep CDX.txt --freq --out CDX
plink --bfile Guangxi.qc2_asian_merge --keep CHB.txt --freq --out CHB
plink --bfile Guangxi.qc2_asian_merge --keep CHS.txt --freq --out CHS
plink --bfile Guangxi.qc2_asian_merge --keep KHV.txt --freq --out KHV
plink --bfile Guangxi.qc2_asian_merge --keep Han.txt    --freq --out Han
plink --bfile Guangxi.qc2_asian_merge --keep Zhuang.txt --freq --out Zhuang
plink --bfile Guangxi.qc2_asian_merge --keep Yao.txt    --freq --out Yao
plink --bfile Guangxi.qc2_asian_merge --keep Miao.txt   --freq --out Miao
plink --bfile Guangxi.qc2_asian_merge --keep Mulao.txt  --freq --out Mulao
plink --bfile Guangxi.qc2_asian_merge --keep Dong.txt   --freq --out Dong
plink --bfile Guangxi.qc2_asian_merge --keep Maonan.txt --freq --out Maonan
plink --bfile Guangxi.qc2_asian_merge --keep Buyi.txt   --freq --out Buyi
plink --bfile Guangxi.qc2_asian_merge --keep Jing.txt   --freq --out Jing
plink --bfile Guangxi.qc2_asian_merge --keep Man.txt    --freq --out Man

# ADMIXTURE ----
for K in {1..5}
do
{
    admixture --cv Guangxi.qc2.prune01.bed $K -j10 | tee log${K}.out
} &
done
