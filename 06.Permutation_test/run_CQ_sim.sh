#!/bin/bash
n=1000
p1=hz.pop.txt
p2=th.pop.txt

:>run.cmd

for i in `seq 1 $n`; do
    paste <(cut -f1 $p1 | shuf) <(cut -f2 $p1) >pop.$i.txt
    paste <(cut -f1 $p2 | shuf) <(cut -f2 $p2) >>pop.$i.txt
    echo "perl calc_df_CQ.pl hzthcq.vcf.gz pop.$i.txt HZ2 TH2 >sim.$i.xls" >>run.cmd
done
