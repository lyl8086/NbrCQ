#!/bin/bash
vcf=$1
pop=$2
run=$3
thr=$4
pre=$5
[ $# -lt 5 ] && echo $0 [vcf] [pop] [num_perm] [thr] [pre] && exit 0

# real fst
awk '{print $1,$1,$2}' $pop >0.fam
plink --vcf $vcf --make-bed --within 0.fam --chr-set 77 --fst --allow-extra-chr --out $pre >/dev/null

# permutation
function perm {
local i=$1
local pop=$2
local vcf=$3
local pre=$4

cut -f1 $pop | shuf | paste - <(cut -f2 $pop) | awk '{print $1,$1,$2}' >$i.fam; \
plink --bfile $pre --within $i.fam --chr-set 77 --fst --allow-extra-chr --out $i >/dev/null
}

export -f perm
seq 1 $run | parallel -j$thr "perm {} '$pop' '$vcf' '$pre'"

# get perm fst
:>$pre.fst.perm.txt
for i in `seq 1 $run`; do
	grep 'Weighted Fst estimate:' $i.log | cut -d ':' -f2 | sed -E 's/ //g' >>$pre.fst.perm.txt
done
# get real fst
grep 'Weighted Fst estimate:' $pre.log | cut -d ':' -f2 | sed -E 's/ //g' > $pre.fst.real.txt

rm *.fam *.fst *.nosex *.log

# R code
cat << EOF >$pre.calc_p.R
real <- as.numeric(readLines("$pre.fst.real.txt"))
perm <- as.numeric(readLines("$pre.fst.perm.txt"))

pval <- (sum(perm >= real)+1) / (length(perm)+1)

cat("Fst:", real, "P-value:", pval, "\n")
EOF

Rscript $pre.calc_p.R