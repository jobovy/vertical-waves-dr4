#!/bin/bash
# Download the full Gaia DR4 GaiaSourceWithRv bulk product (1788 VOParquet
# files, 29 GB, 84,325,724 rows) and verify the MD5 sums.
# Usage: scripts/download_rv_product.sh <datadir>
set -e
DATADIR=${1:-/geir_data/scr/bovy/vertical-waves-dr4/data}
BASE=https://cdn.gea.esac.esa.int/Gaia/gdr4/GaiaSourceWithRv
OUT=$DATADIR/GaiaSourceWithRv
mkdir -p $OUT
cd $OUT
curl -s -A "Mozilla/5.0" $BASE/_data_file_sizes.txt -o _data_file_sizes.txt
curl -s -A "Mozilla/5.0" $BASE/_MD5SUM.txt -o _MD5SUM.txt
cut -f1 _data_file_sizes.txt | sed 's|^\./||' | \
    xargs -P 8 -I{} sh -c 'f="{}"; [ -s "$f" ] || { mkdir -p "$(dirname "$f")"; curl -s --retry 20 --retry-delay 10 -A "Mozilla/5.0" -o "$f" "'$BASE'/$f"; }'
md5sum -c --quiet _MD5SUM.txt && echo "ALL MD5 OK"
