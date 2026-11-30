# Estimate LD decay and quantify LD across genomic blocks and chromosomes.

# LD decay ----
plink --bfile Guangxi.qc2 \
      --r2 \
      --ld-window-kb 1000 \
      --ld-window 99999 \
      --ld-window-r2 0 \
      --out Guangxi.qc2

# Chromosome and block XLD ----
run_xld() {
prefix=$1
thread_num=$2
xld=$3
block_size=$4
chr=$(awk '{print $1}' ${prefix}.bim | sort -u | wc -l)

### High-resolution LD
for i in $(seq ${chr})
do
    awk -v OFS='\t' -v chr=$i -v size=$block_size '$1 == chr {count++; if(count%size==1){block++}; print $2, chr"_"block}' ${prefix}.bim > ${prefix}_chr${i}.tmp
done

cat ${prefix}_chr*.tmp > ${prefix}_block${block_size}.txt
rm ${prefix}_chr*.tmp

if [[ $xld -eq 0 ]]
then
    gear --bfile ${prefix} --snp-tag ${prefix}_block${block_size}.txt --xld --threads ${thread_num} --out ${prefix}_${block_size} > ${prefix}_${block_size}.log 2>&1
else
    gear --bfile ${prefix} --snp-tag ${prefix}_block${block_size}.txt --xld --xld-alg 1 --iter 200 --threads ${thread_num} --out ${prefix}_${block_size} > ${prefix}_${block_size}.log 2>&1
fi

###Norm I and Norm II
for j in `seq ${chr}`
do
   plink2 --bfile ${prefix} --chr-set ${chr} --chr ${j} --silent --make-bed --out ${prefix}_${j}
   gear --bfile ${prefix}_${j} --propc --threads ${thread_num} --max-it 50 --evec 30 --out ${prefix}_${j} > ${prefix}_${j}.log 2>&1
done

if [[ $xld -eq 0 ]]
then
    gear --bfile ${prefix} --xld --threads ${thread_num} --out ${prefix}
else
    gear --bfile ${prefix} --xld --xld-alg 1 --iter 200 --threads ${thread_num} --out ${prefix}
fi
}
run_xld Guangxi.qc2 60 1 500
run_xld guangxi.tiantanimpute.rsq0.4.qc2 72 1 1000

# Shared variants with UK Biobank ----
nohup gear --bfile guangxi.tiantanimpute.rsq0.4.qc2 --extract guangxi.common.snplist.txt --xld --xld-alg 1 --iter 50 --threads 40 --out guangxi.ukbcommon &
