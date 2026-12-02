#!/usr/bin/env bash
# Fetch AADR v66.p1 (1240K and HO, Harvard Dataverse doi:10.7910/DVN/FFIDCW,
# CC0) into ~/data/aadr_v66p1 and check the release's md5 sums.
set -euo pipefail
D=$HOME/data/aadr_v66p1; mkdir -p $D; cd $D
get() { curl -fsSL --retry 5 -o "$2" "https://dataverse.harvard.edu/api/access/datafile/$1"; }
get 13995422 v66.p1__files.md5sum
for pair in 13994829:v66.p1_1240K.aadr.patch.PUB.geno 13994513:v66.p1_1240K.aadr.patch.PUB.ind \
            13994514:v66.p1_1240K.aadr.patch.PUB.snp 13994515:v66.p1_1240K.aadr.PUB.anno \
            13994808:v66.p1_HO.aadr.patch.PUB.geno 13994526:v66.p1_HO.aadr.patch.PUB.ind \
            13994527:v66.p1_HO.aadr.patch.PUB.snp 13994528:v66.p1_HO.aadr.PUB.anno; do
  get "${pair%%:*}" "${pair#*:}" &
done
wait
sed -E "s/^ *[0-9]+\t//" v66.p1__files.md5sum | grep -E "1240K|_HO\." | grep -v compatibility | md5sum -c - && echo FETCH-DONE
