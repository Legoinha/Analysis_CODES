#!/usr/bin/env bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -L)"
MACRO_NAME="Flat_TREEs.C"
PLOT_MACRO_NAME="PlotReweightComparison.C"
FILELIST_DIR="${FLAT_FILELIST_DIR:-${SCRIPT_DIR}/filelists}"   # FLAT_FILELIST_DIR: optional other list directory (with DATA/ and MC/)
MC_NORM_FILE="${SCRIPT_DIR}/config/mc_normalization.csv"
REWEIGHT_PLOT_DIR="${SCRIPT_DIR}/reweighting_comparisons"

SYSTEM="$1"
KIND="$2"
TREE="$3"
PARTICLE="${4:-}"
PVSNP="${5:-}"
# Optional sample tag, e.g. "_private" or "_official": only file lists whose name contains it are used,
# and it is appended to the output name. Without it, tagged lists (*_private*, *_official*) are ignored.
SAMPLE="${6:-}"

FILELIST_SUBDIR="${FILELIST_DIR}/${KIND}"

CASETAG="${PARTICLE}${PVSNP}"
SHARING_DIR="/eos/user/h/hmarques/RUN3_Data_MC_sharing"
if [[ "${TREE}" == "ntmix" ]]; then
  OUTPUT_SYSTEM="${SYSTEM}"
  if [[ "${SYSTEM}" == "ppRef" ]]; then
    OUTPUT_SYSTEM="ppRef24"
  fi
  OUTPUT_DIR="${SHARING_DIR}/X3872/${OUTPUT_SYSTEM}"
else
  OUTPUT_DIR="${SHARING_DIR}/Bmesons/${SYSTEM}"
fi
mkdir -p "${OUTPUT_DIR}"
echo "Writing flattened samples to ${OUTPUT_DIR}"

FINAL_OUTPUT="${OUTPUT_DIR}/flat_${TREE}_${SYSTEM}_${KIND}${CASETAG}${SAMPLE}.root"
TMP_OUTPUT="$(mktemp "/tmp/flat_${TREE}_${SYSTEM}_${KIND}${CASETAG}${SAMPLE}.XXXXXX.root")"
INDEXED_OUTPUTS=()
MATCHED_LISTS=()
SYSTEM_MATCH="${SYSTEM,,}"
KIND_MATCH="${KIND,,}"
TREE_MATCH="${TREE,,}"
PARTICLE_MATCH="${PARTICLE,,}"
PVSNP_MATCH="${PVSNP,,}"
SAMPLE_MATCH="${SAMPLE,,}"

# For DATA, only the system matters. For MC ntmix, particle matters too. For other MC, tree is enough.
while IFS= read -r list_path; do
  list_name="$(basename "${list_path}")"
  list_match="${list_name,,}"
  if [[ -n "${SAMPLE_MATCH}" ]]; then
    [[ "${list_match}" == *"${SAMPLE_MATCH}"* ]] || continue
  else
    [[ "${list_match}" == *"_private"* || "${list_match}" == *"_official"* ]] && continue
  fi

  if [[ "${KIND}" == "DATA" ]]; then
    if [[ "${list_match}" == *"${KIND_MATCH}"* && "${list_match}" == *"${SYSTEM_MATCH}"* ]]; then
      MATCHED_LISTS+=("${list_path}")
    fi
  else
    if [[ "${TREE}" == "ntmix" ]]; then
      if [[ "${list_match}" == *"${KIND_MATCH}"* && "${list_match}" == *"${SYSTEM_MATCH}"* && "${list_match}" == *"${TREE_MATCH}"* && "${list_match}" == *"${PARTICLE_MATCH}"* ]]; then
        if [[ "${PVSNP_MATCH}" == *"nonprompt"* ]]; then
          [[ "${list_match}" == *"nonprompt"* ]] && MATCHED_LISTS+=("${list_path}")
        else
          [[ "${list_match}" != *"nonprompt"* ]] && MATCHED_LISTS+=("${list_path}")
        fi
      fi
    else
      if [[ "${list_match}" == *"${KIND_MATCH}"* && "${list_match}" == *"${SYSTEM_MATCH}"* && "${list_match}" == *"${TREE_MATCH}"* ]]; then
        MATCHED_LISTS+=("${list_path}")
      fi
    fi
  fi
done < <(find "${FILELIST_SUBDIR}" -type f -name '*.txt' | sort)

if [[ ${#MATCHED_LISTS[@]} -eq 0 ]]; then
  echo "No file list in ${FILELIST_SUBDIR} matches ${SYSTEM} ${KIND} ${TREE} ${PARTICLE} ${PVSNP} ${SAMPLE}" >&2
  exit 1
fi
echo "File lists used: ${MATCHED_LISTS[*]}"

cd "${SCRIPT_DIR}"

# MC: flatten all matched lists in one run. The pThat weights need n_gen of every
# pThat sample of the group, counted over all of its files.
COMBINED_LIST=""
if [[ "${KIND}" == "MC" ]]; then
  COMBINED_LIST="$(mktemp "/tmp/filelist_${TREE}_${SYSTEM}_MC${CASETAG}${SAMPLE}.XXXXXX.txt")"
  awk 1 "${MATCHED_LISTS[@]}" > "${COMBINED_LIST}"
  MATCHED_LISTS=("${COMBINED_LIST}")
fi

# Run the flattener once per matched list and tag each chunk with _0, _1, _2, ...
for idx in "${!MATCHED_LISTS[@]}"; do
  FILELIST="${MATCHED_LISTS[$idx]}"
  NUN="${SAMPLE}_${idx}"
  OUTPUT_CHUNK="flat_${TREE}_${SYSTEM}_${KIND}${CASETAG}${NUN}.root"
  OUTPUT_CHUNK_PATH="${SCRIPT_DIR}/${OUTPUT_CHUNK}"

  # Flat_TREEs.C creates the chunk in SCRIPT_DIR. Keep it there until hadd has
  # finished so every ROOT key remains readable at the path where it was made.
  rm -f "${OUTPUT_CHUNK_PATH}"
  root -l -b -q "${MACRO_NAME}(\"${FILELIST}\",\"${NUN}\",\"${TREE}\",\"${SYSTEM}\",\"${KIND}\",\"${PARTICLE}\",\"${PVSNP}\",\"${MC_NORM_FILE}\")"
  INDEXED_OUTPUTS+=("${OUTPUT_CHUNK_PATH}")
done

# Always build a fresh, self-contained final ROOT file with hadd, including the
# one-chunk case. This avoids retaining transient references to a renamed chunk
# when the final file is opened immediately through EOS.
hadd -f "${TMP_OUTPUT}" "${INDEXED_OUTPUTS[@]}"
mv -f "${TMP_OUTPUT}" "${FINAL_OUTPUT}"
rm -f "${INDEXED_OUTPUTS[@]}" ${COMBINED_LIST:+"${COMBINED_LIST}"}

# Compare the unweighted and pThat-reweighted reconstructed pT and generator pThat
# shapes only after all chunks have been merged. The reweighted pThat spectrum must
# be smooth across the sample thresholds; a step points to a wrong xsec or n_gen.
if [[ "${KIND}" == "MC" ]]; then
  FLAT_TREE_NAME="${TREE}${PARTICLE}"
  for VARIABLE in Bpt pthat; do
    root -l -b -q "${PLOT_MACRO_NAME}(\"${FINAL_OUTPUT}\",\"${FLAT_TREE_NAME}\",\"${TREE}\",\"${SYSTEM}${SAMPLE}\",\"${PARTICLE}\",\"${PVSNP}\",\"${REWEIGHT_PLOT_DIR}\",\"${VARIABLE}\",\"pThatreweight\",100)"
  done
fi
