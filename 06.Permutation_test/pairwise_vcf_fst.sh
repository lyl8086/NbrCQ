#!/bin/bash
pop=$1
vcf=$2
pva=$3
thr=$4

[ ! -f "in.bed" ] && plink --vcf $vcf --make-bed --chr-set 77 --allow-extra-chr --out in >/dev/null

mapfile -t files < <(awk '$2 != "" && !seen[$2]++ {print $2}' "$pop")

n=${#files[@]}
declare -A matrix
declare -A pmatrix

function fst {
    local p=$1
    [ ! -f "$p.log" ] && plink --bfile in --within $p.pop --chr-set 77 --fst --allow-extra-chr --out $p >/dev/null
    rm $p.fst $p.nosex 2>/dev/null
}

# pair-wise fst
for ((i=0; i<n; i++)); do
    for ((j=i+1; j<n; j++)); do
        f1="${files[i]}"
        f2="${files[j]}"
        awk -v p=$f1 '$2==p {print $1"\t"$1"\t"$2}' $pop >$f1-$f2.pop
        awk -v p=$f2 '$2==p {print $1"\t"$1"\t"$2}' $pop >>$f1-$f2.pop
        fst $f1-$f2
        matrix["$f1,$f2"]=`grep 'Weighted Fst estimate:' $f1-$f2.log | cut -d ':' -f2 | sed -E 's/ //g'`
        matrix["$f2,$f1"]=${matrix["$f1,$f2"]}
    done
done

# out fst matrix
echo "Fst matrix:"
printf "%-12s" ""
for f in "${files[@]}"; do
    printf "%-12s" "$f"
done
echo

for ((i = 0; i < n; i++)); do
    f1="${files[i]}"
    printf "%-12s" "$f1"
    for ((j = 0; j < n; j++)); do
        if [ $i -eq $j ]; then
            printf "%-12s" "-"
        else
            f2="${files[j]}"
            result="${matrix[$f1,$f2]}"
            printf "%-12s" "$result"
        fi
    done
    echo
done

function calc_p {
    # 1. no. of perm
    # 2. which pair of pop
    local run=$1
    local pre=$2
    local pop_file=${pre}.pop
    
    # gen random pop
    R --slave -e "
    pop <- read.table('$pop_file')
    fid <- pop\$V1
    iid <- pop\$V2
    pop_col <- pop\$V3
    perms <- replicate('$run', sample(pop_col))
    for (i in 1:ncol(perms)) {
        fam_data <- paste(fid, iid, perms[,i], sep=' ')
        write.table(fam_data, file=paste0(i, '.fam'), 
                row.names=FALSE, col.names=FALSE, quote=FALSE)
    }
    "
    
    export run pre
    
    seq 1 "$run" | parallel -j"$thr" '
        plink --bfile in \
              --within {}.fam \
              --chr-set 77 \
              --fst \
              --allow-extra-chr \
              --out {} \
              >/dev/null
              
        grep "Weighted Fst estimate:" {}.log | cut -d ":" -f2 | tr -d " "

        rm -f {}.fam {}.fst {}.nosex {}.log
    ' > "${pre}.fst.perm.txt"
    
    # get real fst
    grep 'Weighted Fst estimate:' $pre.log | cut -d ':' -f2 | sed -E 's/ //g' > $pre.fst.real.txt
    # calc p 
    R --slave -e "
    real <- as.numeric(readLines('$pre.fst.real.txt'))
    perm <- as.numeric(readLines('$pre.fst.perm.txt'))
    pval <- (sum(perm >= real)+1) / (length(perm)+1)
    write(pval, file='$pre.p.txt', ncolumns=1) 
    "

}

function perm_fst {
for ((i=0; i<n; i++)); do
    for ((j=i+1; j<n; j++)); do
        f1="${files[i]}"
        f2="${files[j]}"
        pre=$f1-$f2
        [ ! -f "$pre.p.txt" ] && calc_p $pva $pre
        pmatrix["$f1,$f2"]=`cat $pre.p.txt`
        pmatrix["$f2,$f1"]=${pmatrix["$f1,$f2"]}
    done
done
}

function p_ma {
# out p matrix
echo "P matrix:"
printf "%-12s" ""
for f in "${files[@]}"; do
    printf "%-12s" "$f"
done
echo

for ((i = 0; i < n; i++)); do
    f1="${files[i]}"
    printf "%-12s" "$f1"
    for ((j = 0; j < n; j++)); do
        if [ $i -eq $j ]; then
            printf "%-12s" "-"
        else
            f2="${files[j]}"
            result="${pmatrix[$f1,$f2]}"
            printf "%-12s" "$result"
        fi
    done
    echo
done
}


[ ! -z "$pva" ] && \
# pair-wise perm fst
perm_fst

[ ! -z "$pva" ] && \
echo && \
p_ma


