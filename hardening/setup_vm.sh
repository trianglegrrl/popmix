#!/usr/bin/env bash
# Provision an Ubuntu 24.04 VM for popmix's live-data hardening (TASKS.md Q):
# popmix 1.0.0 from PyPI and from source, and the reference tools it is
# compared with. Logs to ~/setup.log; writes ~/tools/VERSIONS when done.
set -euxo pipefail
export DEBIAN_FRONTEND=noninteractive
sudo apt-get update -q
sudo apt-get install -y -q build-essential git curl unzip pkg-config cmake \
  python3-venv python3-dev r-base r-base-dev libgsl-dev libopenblas-dev \
  liblapack-dev liblapacke-dev libcurl4-openssl-dev libssl-dev libxml2-dev libfontconfig1-dev \
  libharfbuzz-dev libfribidi-dev libfreetype-dev libpng-dev libtiff-dev libjpeg-dev \
  libfftw3-dev bcftools samtools tabix bwa htop time parallel zstd
T=$HOME/tools; mkdir -p $T/bin
# plink2
curl -fsSL -o /tmp/plink2.zip https://s3.amazonaws.com/plink2-assets/alpha6/plink2_linux_avx2_20250129.zip || \
  curl -fsSL -o /tmp/plink2.zip https://s3.amazonaws.com/plink2-assets/plink2_linux_avx2_latest.zip
unzip -o /tmp/plink2.zip -d $T/bin
# ADMIXTURE 1.3.0
curl -fsSL https://dalexander.github.io/admixture/binaries/admixture_linux-1.3.0.tar.gz | tar xz -C /tmp
cp /tmp/dist/admixture_linux-1.3.0/admixture $T/bin/
# AdmixTools 8.0.2 (convertf, qp*) and EIGENSOFT 8 (smartpca)
git clone -q --depth 1 --branch v8.0.2 https://github.com/DReichLab/AdmixTools.git $T/AdmixTools
(cd $T/AdmixTools/src && make -j8 convertf qpDstat qpAdm qpGraph qpWave qp3Pop || true)
for b in convertf qpDstat qpAdm qpGraph qpWave qp3Pop; do [ -x $T/AdmixTools/src/$b ] && cp $T/AdmixTools/src/$b $T/bin/; done
git clone -q --depth 1 https://github.com/DReichLab/EIG.git $T/EIG
(cd $T/EIG/src && make -j8 smartpca LDLIBS="-lgsl -lopenblas -lm -lpthread -llapacke" || true); cp $(ls $T/EIG/src/eigensrc/smartpca $T/EIG/src/smartpca 2>/dev/null | head -1) $T/bin/
# DATES
git clone -q --depth 1 https://github.com/priyamoorjani/DATES.git $T/DATES
(cd $T/DATES/src && make -j8 || true); find $T/DATES -maxdepth 3 -type f -name dates -perm -u+x -exec cp {} $T/bin/ \; || true
# admixtools2 in R
sudo Rscript -e 'install.packages(c("remotes","tidyverse","jsonlite"), repos="https://cloud.r-project.org", Ncpus=8)'
sudo Rscript -e 'remotes::install_github("uqrmaie1/admixtools", upgrade="never")'
# ROLLOFF's rexpfit.r fits with DEoptim (tests/golden/rolloff/generate_rolloff.py)
mkdir -p ~/R/popmix-references
Rscript -e 'install.packages("DEoptim", lib="~/R/popmix-references", repos="https://cloud.r-project.org")'
# popmix: the released wheel, and the source for the harness
python3 -m venv $HOME/venv
$HOME/venv/bin/pip install -q --upgrade pip
$HOME/venv/bin/pip install -q popmix==1.0.0 numpy pandas pyyaml hypothesis pytest
git clone -q https://github.com/trianglegrrl/popmix.git $HOME/popmix
curl -fsSL https://sh.rustup.rs | sh -s -- -y --profile minimal
{
  echo "popmix $($HOME/venv/bin/popmix --version)"
  echo "plink2 $($T/bin/plink2 --version)"
  echo "admixture $($T/bin/admixture --help 2>&1 | head -1)"
  echo "admixtools2 $(Rscript -e 'cat(as.character(packageVersion("admixtools")))')"
  echo "AdmixTools v8.0.2 $(git -C $T/AdmixTools rev-parse HEAD)"
  echo "EIG $(git -C $T/EIG rev-parse HEAD)"
  echo "DATES $(git -C $T/DATES rev-parse HEAD)"
  ls $T/bin
} > $T/VERSIONS
# The goldens' reference data are built in the clone, not here, and slow
# goldens skip without them (pytest -rs names each): the AADR cache
# (tests/golden/aadr/build_aadr_v66p1.py), then the simulated DATES data
# (tests/golden/dates/build_family.py), full-precision smartpca
# (tests/golden/eigensoft/build_smartpca.sh), DATES
# (tests/golden/dates/build_dates.sh) and ROLLOFF
# (tests/golden/rolloff/build_rolloff.sh).
echo SETUP-DONE
