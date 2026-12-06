#!/bin/bash
#SBATCH -A m4341
#SBATCH -C cpu
#SBATCH -q debug
#SBATCH -N1
#SBATCH -n1
#SBATCH -c64
#SBATCH -t 00:30:00
#SBATCH -J pga-one-ab
#SBATCH -o %x.%j.log
# Compare only the ONE parser change. Preserve the historical alignment logic in both arms.
set -euo pipefail
export LC_ALL=C OMP_NUM_THREADS=1
upstream=178afcbba2f79abc1686e3bd2b8a916969467e83
root=$SCRATCH/pga-spgemm-$SLURM_JOB_ID
mkdir "$root"; cd "$root"
src=${PGA_FASTGA_SOURCE:-$HOME/pga-build/fastga-fix}
patch_repo=${PGA_VENDOR_REPO:-$HOME/pga-build/onelib-schema-ub}
mkdir tmp
export TMPDIR=$root/tmp
gcc --version >compiler
echo "$upstream" >upstream.commit
for arm in upstream guarded; do
    mkdir "$arm"
    git -C "$src" archive "$upstream" | tar -x -C "$arm"
    if [[ $arm == guarded ]]; then
        git -C "$patch_repo" show fa7ebea:lib/ONElib.c >"$arm/ONElib.c"
    fi
    git hash-object "$arm/ONElib.c" >"$arm/onelib.blob"
    make -C "$arm" -j4 FastGA ALNtoPAF >"$arm/build.log" 2>&1
    sha256sum "$arm"/{FastGA,ALNtoPAF} >"$arm/binaries.sha256"
    for name in small6 yeast7; do
        if [[ $name == small6 ]]; then stem=$SCRATCH/pga-spgemm-62614166/input/small6; f=10; threads=2
        else stem=$SCRATCH/pga-fixtures/yeast/yeast7; f=100; threads=8; fi
        dest=$root/$arm/$name
        mkdir "$dest" "$dest/tmp"
        (cd "$(dirname "$stem")"
         export PATH="$root/$arm:$HOME/FASTGA:$PATH"
         srun -n1 --cpu-bind=cores "$root/$arm/FastGA" "-T$threads" "-f$f" "-1:$dest/result" "-P$dest/tmp" "$(basename "$stem")" >"$dest/align.stdout"
         "$root/$arm/ALNtoPAF" "-T$threads" "$dest/result.1aln") >"$dest/raw.paf" 2>"$dest/run.log"
        sort -S 512M "$dest/raw.paf" >"$dest/sorted.paf"
    done
done
# A difference here is a regression in the vendor-only change.
for name in small6 yeast7; do cmp "upstream/$name/sorted.paf" "guarded/$name/sorted.paf"; done
# For large fixtures reuse their independent upstream alignments. Confirm converter
# output against the manifest's original bytes after sorting, with both builds.
for name in primates4 primates14; do
    dir=$SCRATCH/pga-fixtures/$name-chr6
    sort -S 1G "$dir/gold.paf" >"$name.original"
    for arm in upstream guarded; do
        mkdir "$arm/$name"
        (cd "$dir"; "$root/$arm/ALNtoPAF" -T16 gold.1aln) | sort -S 1G >"$arm/$name/sorted.paf"
        cmp "$arm/$name/sorted.paf" "$name.original"
    done
done
printf 'dataset\tupstream_rows\tbounded_rows\tupstream_only\tbounded_only\tupstream_sha256\tbounded_sha256\n' >comparison.tsv
for name in small6 yeast7 primates4 primates14; do
    case $name in
        small6) bounded=$SCRATCH/pga-spgemm-62710156/sorted.paf;;
        yeast7) bounded=$SCRATCH/pga-spgemm-62691239/yeast7/sorted.paf;;
        primates4) bounded=$SCRATCH/pga-spgemm-62691240/primates4/sorted.paf;;
        primates14) bounded=$SCRATCH/pga-spgemm-62691241/primates14/sorted.paf;;
    esac
    a=upstream/$name/sorted.paf
    comm --check-order -23 "$a" "$bounded" | wc -l >"$name.upstream-only"
    comm --check-order -13 "$a" "$bounded" | wc -l >"$name.bounded-only"
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$name" "$(wc -l <"$a")" "$(wc -l <"$bounded")" \
        "$(cat "$name.upstream-only")" "$(cat "$name.bounded-only")" "$(sha256sum "$a" | cut -d' ' -f1)" \
        "$(sha256sum "$bounded" | cut -d' ' -f1)" >> comparison.tsv
done
touch PASS
