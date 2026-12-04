#!/bin/bash
#
# 1D linear advection: runs of one scheme order and one threshold eps.
#
# usage (from any directory, after the build of the programs in code/build):
#   ./run_advection_1d.sh [order] [eps]        e.g. ./run_advection_1d.sh 2 1e-4
#
# Writes in data/advection_1d/order0<order>/ (gzipped h5 files, read by the pages of the book):
#   uniform/L<l>.h5.gz                 reference scheme on the uniform mesh at level l = 7..12
#   eps<eps>/shat0/L<l>.h5.gz          adaptive scheme, direct evaluation of the fluxes (s_hat = 0)
#   eps<eps>/shat1/L<l>.h5.gz          adaptive scheme, fluxes at the finest level (s_hat = 1)
#   .../L12_ite_<k>.h5.gz              at level 12: solution at t_k = k T/8, k = 0..8
#   reference.npz                      quasi-exact solution (level 15) projected onto levels 7..12

order=${1:-1}
eps=${2:-1e-3}

exe_name=linear_advection
case_name=advection_1d

min_level=3
max_levels="7 8 9 10 11 12"
frame_level=12        # level of the runs saved at t_k = k T/nfiles
nfiles=8
quasi_exact_level=15

here=$(cd "$(dirname "$0")" && pwd)
exe=$here/build/$exe_name
dir=${DATA_DIR:-$here/../data}/$case_name/order0$order

set -e

# run <output directory> <name> <options of the program>
# -> <output directory>/<name>.h5.gz (final time) and, with --nfiles, <name>_ite_<k>.h5.gz
run() {
    local outdir=$1 name=$2
    shift 2
    local tmp last=-1 k f
    tmp=$(mktemp -d)
    mkdir -p "$outdir"
    echo "$exe_name --order $order $*"
    "$exe" --order "$order" "$@" --path "$tmp" --filename "$name" > "$tmp/log.txt"
    for f in "$tmp/${name}"_level_*_ite_*.h5; do
        [ -e "$f" ] || continue
        k=${f##*_ite_}; k=${k%.h5}
        gzip -c "$f" > "$outdir/${name}_ite_$k.h5.gz"
        if [ "$k" -gt "$last" ]; then last=$k; cp "$f" "$tmp/$name.h5"; fi
    done
    gzip -c "$tmp/$name.h5" > "$outdir/$name.h5.gz"
    rm -rf "$tmp"
}

frames() { [ "$1" -eq "$frame_level" ] && echo "--nfiles $nfiles"; true; }

# quasi-exact solution on the uniform mesh at level 15
run "$dir/reference_raw" "L$quasi_exact_level" \
    --min-level $quasi_exact_level --max-level $quasi_exact_level --nfiles $nfiles
python "$here/mrpost.py" reference "$dir"

for max_level in $max_levels; do
    # reference scheme on the uniform mesh at level max_level
    run "$dir/uniform" "L$max_level" --min-level $max_level --max-level $max_level $(frames $max_level)

    # adaptive scheme, direct evaluation of the fluxes (s_hat = 0)
    run "$dir/eps$eps/shat0" "L$max_level" --min-level $min_level --max-level $max_level \
        --mr-eps $eps --finer-level-flux 0 $(frames $max_level)

    # adaptive scheme, fluxes at the finest level (s_hat = 1)
    run "$dir/eps$eps/shat1" "L$max_level" --min-level $min_level --max-level $max_level \
        --mr-eps $eps --finer-level-flux -1 $(frames $max_level)
done
