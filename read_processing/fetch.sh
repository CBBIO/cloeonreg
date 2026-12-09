#!/bin/bash
# Download the 80 FASTQ files of ENA PRJEB69285 (this study; 40 lane runs; status suppressed, files still served by ENA FTP)
# and verify md5 against the ENA Webin run-files report (runs.tsv). Gentle: 3 streams, resumable, retries for up to 24 h.
# Marker in logs/fetch.log: "VERIFIED n/80".
D=${D:-~/cloeon_prjeb69285}; cd $D; mkdir -p fastq logs
get() { f=$1; u=$2; m=$3; end=$(( $(date +%s) + 86400 ))
  while [ $(date +%s) -lt $end ]; do
    if [ -s fastq/$f ] && [ "$(stat -c %s fastq/$f)" -ge "$4" ]; then
      [ "$(md5sum fastq/$f | cut -d' ' -f1)" = "$m" ] && { echo "OK $f"; return 0; } || rm -f fastq/$f
    fi
    for p in ftp https; do
      curl -s -L -C - --connect-timeout 60 --speed-limit 20000 --speed-time 180 -o fastq/$f "${u/https/$p}" 2>/dev/null
      [ -s fastq/$f ] && [ "$(stat -c %s fastq/$f)" -ge "$4" ] && break
    done
    [ -s fastq/$f ] && [ "$(stat -c %s fastq/$f)" -ge "$4" ] || sleep 300
  done; echo "FAIL $f"; }
export -f get
tail -n +2 runs.tsv | awk -F'\t' '{print $3, $6, $5, $4}' | xargs -P 3 -n 4 bash -c 'get "$@"' _ > logs/fetch_detail.log 2>&1
echo "VERIFIED $(grep -c '^OK' logs/fetch_detail.log)/80" >> logs/fetch.log
