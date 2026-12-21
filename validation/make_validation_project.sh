#!/usr/bin/env bash
# make_validation_project.sh - create a SYBR project with known breakpoints from
# the fixed data set in validation_data.tar.xz. Nothing is downloaded or simulated,
# so every project gets the same genomes, truth set and alignments, and the same result.
#
#   validation/make_validation_project.sh [--align] [project-dir]
#
#   --align      compute the Satsuma and LastZ alignments instead of using the
#                shipped ones (about 1.5 h). The genomes stay the same, but alignment
#                is not exactly repeatable, so EBR edges can differ slightly.
#
# The default project-dir is validation_project. Then:
#   cd <project-dir> && sybr run -j <cores> -w 25000,50000,75000 -p 3000
#   (or sbatch submit_sybr.sh)
#   sybr exec --project . python3 validation/evaluate_validation.py --project .

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_SRC="$HERE/validation_data.tar.xz"
ALIGN=0
ARGS=()
while [ $# -gt 0 ]; do
    case "$1" in
        --align)    ALIGN=1 ;;
        -h|--help)  sed -n '2,15p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
        -*)         echo "unknown option: $1" >&2; exit 1 ;;
        *)          ARGS+=("$1") ;;
    esac
    shift
done
PROJECT="${ARGS[0]:-validation_project}"
[ -e "$DATA_SRC" ] || { echo "validation data not found: $DATA_SRC" >&2; exit 1; }
DATA_SRC="$(cd "$(dirname "$DATA_SRC")" && pwd)/$(basename "$DATA_SRC")"
SYBR="${SYBR:-$(command -v sybr || echo "$HERE/../sybr")}"
[ -x "$SYBR" ] || { echo "sybr not found - put it on PATH or set SYBR=/path/to/sybr" >&2; exit 1; }

if [ -f "$DATA_SRC" ]; then
    DATA="$(mktemp -d)"
    trap 'rm -rf "$DATA"' EXIT
    tar -C "$DATA" -xJf "$DATA_SRC"
else
    DATA="$DATA_SRC"
fi
[ -f "$DATA/MANIFEST.md5" ] || { echo "$DATA_SRC: no MANIFEST.md5 - not validation data" >&2; exit 1; }
(cd "$DATA" && md5sum -c --quiet MANIFEST.md5) || { echo "ERROR: $DATA_SRC is damaged" >&2; exit 1; }

if [ ! -f "$PROJECT/run_sybr_config.yaml" ]; then
    "$SYBR" init "$PROJECT"
fi
PROJECT="$(cd "$PROJECT" && pwd)"

SAT=synteny_processing/Satsuma_alignments
AXT=Ancestor_seq_reconstruction/LastZ_alignments
mkdir -p "$PROJECT/truth" "$PROJECT/validation"
cp "$DATA"/truth/* "$PROJECT/truth/"
cp "$DATA"/inputs/fasta/*.fa "$PROJECT/inputs/fasta/"
cp "$DATA/inputs/Ancestor_seq_reconstruction/tree.txt" \
   "$DATA/inputs/Ancestor_seq_reconstruction/species_info.txt" \
   "$PROJECT/inputs/Ancestor_seq_reconstruction/"
cp "$DATA/inputs/eba_analysis/classification.eba" "$PROJECT/inputs/eba_analysis/"
# the script goes into the project, so `sybr exec` sees it in container mode too
cp "$HERE/evaluate_validation.py" "$PROJECT/validation/"

HAS_ALN=0
if compgen -G "$DATA/inputs/$SAT/*.txt" > /dev/null && compgen -G "$DATA/inputs/$AXT/*.axt" > /dev/null; then
    HAS_ALN=1
fi
USE_ALN=$(( HAS_ALN && ! ALIGN ))
if [ "$USE_ALN" = 1 ]; then
    mkdir -p "$PROJECT/inputs/$SAT" "$PROJECT/inputs/$AXT"
    cp "$DATA/inputs/$SAT"/*.txt "$PROJECT/inputs/$SAT/"
    cp "$DATA/inputs/$AXT"/*.axt "$PROJECT/inputs/$AXT/"
fi

# run_sybr_config.yaml: the simulated reference; enrichment and HGT need data a
# simulation lacks
T="$(nproc 2>/dev/null || echo 1)"; [ "$T" -gt 16 ] && T=16
L=$(( T < 4 ? T : 4 ))
sed -i -E \
    -e 's/^reference_name:.*/reference_name: "Sim_refa"/' \
    -e 's/^reference_species:.*/reference_species: "refa"/' \
    -e 's/^(  enrichment_analysis:).*/\1 false/' \
    -e 's/^(  hgt_overlap_analysis:).*/\1 false/' \
    -e "/^# satsuma_align:\$/{N;N;s/.*/satsuma_align:\n  threads: $T\n  max_parallel: 1/}" \
    -e "/^# lastz_align:\$/{N;N;s/.*/lastz_align:\n  threads: 1\n  max_parallel: $L/}" \
    "$PROJECT/run_sybr_config.yaml"
if [ "$USE_ALN" = 1 ]; then
    sed -i -E 's/^(  run_(satsuma|lastz)_alignment:).*/\1 false/' "$PROJECT/run_sybr_config.yaml"
fi
sed -i 's|^SYBR_ARGS=""|SYBR_ARGS="-w 25000,50000,75000 -p 3000"|' "$PROJECT/submit_sybr.sh"

if [ "$USE_ALN" = 1 ]; then
    NOTE="pre-computed alignments in inputs/ (Satsuma and LastZ stages off)"
else
    NOTE="the run computes the alignments (about 1.5 h)"
fi
cat <<EOF

Validation project ready: $PROJECT
  data      : $DATA_SRC
  alignments: $NOTE
  truth set : $PROJECT/truth/truth_breakpoints.tsv
  run       : cd $PROJECT && $SYBR run -j <cores> -w 25000,50000,75000 -p 3000
              (or: sbatch $PROJECT/submit_sybr.sh)
  evaluate  : $SYBR exec --project $PROJECT python3 validation/evaluate_validation.py --project .
EOF
