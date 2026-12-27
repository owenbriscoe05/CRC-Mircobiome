#!/bin/bash
#get microbes

#config
DB=/u/scratch/s/sissih/k2_standard16
RUNLIST=/u/project/xyang123/sissih/runlist_SRP100445.tsv
WORK=/u/scratch/s/sissih/crc_mb_SRP100445
THREADS=2
READLEN=100

. /u/local/Modules/default/init/modules.sh 2>/dev/null
mkdir -p "$WORK"; cd "$WORK" || exit 1

dl() {  # dl <url> <outfile>
  for a in 1 2 3 4; do
    wget -q --tries=2 --timeout=60 -O "$2" "$1"
    gzip -t "$2" 2>/dev/null && return 0
    echo "  retry $a: $2 incomplete"; sleep 10
  done
  return 1
}

process_run() {  # process_run <run> <ftp>
  local run="$1" ftp="$2"
  [ -f "${run}.bracken" ] && { echo "skip $run (done)"; return; }
  echo "=== $run ==="
  if [[ "$ftp" == *";"* ]]; then                      # paired-end
    local r1=${ftp%;*} r2=${ftp#*;}
    dl "https://$r1" ${run}_1.fastq.gz && dl "https://$r2" ${run}_2.fastq.gz || { echo "BAD $run"; return; }
    kraken2 --db "$DB" --threads $THREADS --gzip-compressed --paired \
            --report ${run}.kreport --output /dev/null ${run}_1.fastq.gz ${run}_2.fastq.gz
    rm -f ${run}_1.fastq.gz ${run}_2.fastq.gz
  else                                                # single-end
    dl "https://$ftp" ${run}.fastq.gz || { echo "BAD $run"; return; }
    kraken2 --db "$DB" --threads $THREADS --gzip-compressed \
            --report ${run}.kreport --output /dev/null ${run}.fastq.gz
    rm -f ${run}.fastq.gz
  fi
 
  [ -s "${run}.kreport" ] && bracken -d "$DB" -i ${run}.kreport -o ${run}.bracken -r $READLEN -l S \
    || echo "empty report for $run"
}

if [ -n "$SGE_TASK_ID" ]; then                        # one run per array task
  line=$(sed -n "${SGE_TASK_ID}p" "$RUNLIST")
  [ -z "$line" ] && exit 0
  process_run "$(echo "$line" | cut -f1)" "$(echo "$line" | cut -f2)"
else                                                  # plain loop over all rows
  while IFS=$'\t' read -r run ftp; do process_run "$run" "$ftp"; done < "$RUNLIST"
fi
