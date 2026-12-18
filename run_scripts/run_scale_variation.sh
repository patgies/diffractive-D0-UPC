#!/bin/bash
# Scale variation: Q = f * m_T and mu_R = r * m_T (m_T of the charm quark), for the factors 1.0 and
# SCALE_FACTORS, all combinations with 1/2 <= f/r <= 2 except f = r = 1 (the central run).
# f = r runs both processes, in .../factor_<f>/. f != r only changes alpha_s, so only the diffractive
# part is run, in .../factor_<f>_mur_<r>/.
# Pb+Pb (run_nucleus.sh), in output/<CHANNEL>/scale_variation/<FRAG>/:
#   FRAG_TYPE=BCFY ./run_scripts/run_scale_variation.sh
# proton with the Pb+Pb flux, for the nuclear edge (run_proton.sh), in output/proton_baseline/:
#   PROTON_BASELINE=1 FRAG_TYPE=BCFY ./run_scripts/run_scale_variation.sh
# p+Pb (run_proton.sh), in output/pPb/scale_variation/<FRAG>/:
#   TARGET=pA FRAG_TYPE=BCFY ./run_scripts/run_scale_variation.sh

# Defaults for p+Pb (the same as in run_proton.sh)
if [[ "${TARGET:-AA}" == "pA" ]]; then
	: "${FLUX_MODEL:=WS}"
	: "${SIGMA_NN:=99}"
	export SIGMA_NN
fi
set -e
cd "$(dirname "$0")/.."
source run_scripts/config.sh

if [[ "$TARGET" == "pA" ]]; then
	OUTBASE=${OUTBASE:-$OUTPUT_ROOT/pPb/scale_variation/$FRAG_TYPE}
	script=./run_scripts/run_proton.sh
elif [[ -n "${PROTON_BASELINE:-}" ]]; then
	OUTBASE=""   # run_proton.sh picks output/proton_baseline/.../<scale_tag>/<FRAG>/
	script=./run_scripts/run_proton.sh
else
	OUTBASE=${OUTBASE:-$OUTPUT_ROOT/$channel_tag/scale_variation/$FRAG_TYPE}
	script=./run_scripts/run_nucleus.sh
fi

factors=$(echo 1.0 $SCALE_FACTORS | tr ' ' '\n' | awk '!seen[$0]++' | tr '\n' ' ')
for f in $factors; do
	for r in $factors; do
		awk -v f="$f" -v r="$r" 'BEGIN { exit !(f/r >= 0.5 && f/r <= 2.0 && !(f == 1 && r == 1)) }' || continue
		if [[ "$f" == "$r" ]]; then
			proc=$PROCESS
		elif [[ "$PROCESS" == "exclusive" ]]; then
			continue
		else
			proc=diffractive
		fi
		tag=$(scale_tag "$f" "$r")
		echo "=== $FRAG_TYPE, Q factor $f, mu_R factor $r, $proc ($(date)) ==="
		if [[ -n "$OUTBASE" ]]; then
			SCALE_FACTOR="$f" MU_R_FACTOR="$r" PROCESS="$proc" OUTDIR="$OUTBASE/$tag" "$script"
		else
			SCALE_FACTOR="$f" MU_R_FACTOR="$r" PROCESS="$proc" "$script"
		fi
	done
done

echo "Finished at $(date)"
