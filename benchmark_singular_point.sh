#!/bin/bash

set -euo pipefail

export LC_NUMERIC=C

prg="./line"

card_name="2L-4pt-np-1m-2_bpt5-bpt6"
work_dir_name="2L-box-np-1m-2"

# These identifiers come from the singular-point benchmark staged in the stash.
target_hash="c3dd060f2d8e4d9d810e7fdcd7b90e48a0ea4d8258edc4fcc96b17702ea040b7"
prev_hash="4b5ff5391687ff99870202235f946204225bc4d2c80ebe13fb98f69c294e7bf4"
base_run_dir="dc-bench-test-${card_name}"
eps_index=0

source_parent="../line-app"
stage_root="/tmp/line-singular-bench-${card_name}"
out_dir=""
nthreads=1
precisions_csv="16,24,32,48,64,96,128"

usage() {
  cat <<'EOF'
Usage:
  ./benchmark_singular_point.sh [options]

Options:
  --source-parent DIR   Source parent directory containing the real case
                        data (default: ../line-app).
  --stage-root DIR      Writable local staging directory used for the run
                        (default: /tmp/line-singular-bench-2L-4pt-np-1m-2_bpt5-bpt6).
  --out-dir DIR         Directory where logs and copied outputs are written.
                        Defaults to <stage-root>/results.
  --nthreads N          Value passed to `line --nthreads` (default: 1).
  --precisions LIST     Comma-separated precisions to benchmark
                        (default: 16,24,32,48,64,96,128).
  -h, --help            Show this help.

What it does:
  - stages a minimal writable copy of the real singular subproblem extracted
    from 2L-4pt-np-1m-2_bpt5-bpt6;
  - rewrites only the card precision for each requested benchmark point;
  - runs the true mono-epsilon propagation with `--checkpoint 1 --one-eps`
    in two modes:
      * std = default singular solver
      * dc  = singular solver with `--dc`
  - compares the generated `output/sol.txt` files and prints timing ratios
    so we can see whether DC becomes more efficient at higher precision.
EOF
}

while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --source-parent)
      source_parent="$2"
      shift 2
      ;;
    --stage-root)
      stage_root="$2"
      shift 2
      ;;
    --out-dir)
      out_dir="$2"
      shift 2
      ;;
    --nthreads)
      nthreads="$2"
      shift 2
      ;;
    --precisions)
      precisions_csv="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

if [[ -z "$out_dir" ]]; then
  out_dir="${stage_root%/}/results"
fi

if [[ ! -x "$prg" ]]; then
  echo "Executable not found: $prg" >&2
  echo "Build it first with \`make\`." >&2
  exit 1
fi

if [[ ! -d "$source_parent" ]]; then
  echo "Source parent directory not found: $source_parent" >&2
  exit 1
fi

card_src="${source_parent%/}/cards/${card_name}.txt"
common_src="${source_parent%/}/${work_dir_name}/common"
partial_src="${source_parent%/}/${work_dir_name}/points/${target_hash}/${base_run_dir}/partial"
prev_sol_src="${source_parent%/}/${work_dir_name}/points/${prev_hash}/sol/sol${eps_index}.txt"

for required in "$card_src" "$common_src" "$partial_src" "$prev_sol_src"; do
  if [[ ! -e "$required" ]]; then
    echo "Missing required source path: $required" >&2
    exit 1
  fi
done

stage_parent="${stage_root%/}"
stage_work="${stage_parent}/${work_dir_name}"
stage_card_dir="${stage_parent}/cards"
mkdir -p "$stage_card_dir" "$stage_work" "$out_dir"

rm -f "${stage_card_dir}/${card_name}.txt"
cp "$card_src" "${stage_card_dir}/"
rm -rf "${stage_work}/common"
mkdir -p "${stage_work}/common"
cp "${common_src}/"* "${stage_work}/common/"

parse_precisions() {
  local csv="$1"
  local value
  IFS=',' read -r -a parsed_precisions <<<"$csv"
  if [[ "${#parsed_precisions[@]}" -eq 0 ]]; then
    echo "No precisions provided." >&2
    exit 1
  fi
  for value in "${parsed_precisions[@]}"; do
    if [[ ! "$value" =~ ^[0-9]+$ ]]; then
      echo "Invalid precision value: $value" >&2
      exit 1
    fi
  done
}

write_card_precision() {
  local precision="$1"
  local src_card="$2"
  local dst_card="$3"
  awk -v precision="$precision" '
    BEGIN {
      replaced = 0;
    }
    $1 == "precision:" {
      print "precision: " precision;
      replaced = 1;
      next;
    }
    {
      print;
    }
    END {
      if (!replaced) {
        print "precision: " precision;
      }
    }
  ' "$src_card" >"$dst_card"
}

extract_run_directory() {
  local logfile="$1"
  awk -F': ' '
    $1 == "run directory" {
      print $2;
      exit 0;
    }
  ' "$logfile" 2>/dev/null
}

extract_target_directory() {
  local logfile="$1"
  awk -F': ' '
    $1 == "target directory" {
      print $2;
      exit 0;
    }
  ' "$logfile" 2>/dev/null
}

extract_target_hash_from_log() {
  local logfile="$1"
  awk '
    /^target hash:/ {
      print $3;
      exit 0;
    }
  ' "$logfile" 2>/dev/null
}

extract_prev_hash_from_log() {
  local logfile="$1"
  awk '
    /build prev-run string/ {
      seen_prev = 1;
      next;
    }
    seen_prev && /^target hash:/ {
      print $3;
      exit 0;
    }
  ' "$logfile" 2>/dev/null
}

stage_retry_inputs_from_log() {
  local logfile="$1"
  local run_dir
  local prev_point_hash
  local prev_sol_dir
  local partial_dir

  run_dir="$(extract_run_directory "$logfile")"
  prev_point_hash="$(extract_prev_hash_from_log "$logfile")"

  if [[ -z "$run_dir" ]]; then
    echo "Could not extract run directory from $logfile" >&2
    return 1
  fi

  partial_dir="${run_dir%/}/partial"
  mkdir -p "$partial_dir"
  cp "${partial_src}/pfmat${eps_index}.txt" "$partial_dir/"
  cp "${partial_src}/roots${eps_index}.txt" "$partial_dir/"
  cp "${partial_src}/path${eps_index}.txt" "$partial_dir/"
  cp "${partial_src}/path_tags${eps_index}.txt" "$partial_dir/"
  cp "${partial_src}/sing_lab${eps_index}.txt" "$partial_dir/"

  if [[ -n "$prev_point_hash" ]]; then
    prev_sol_dir="${stage_work}/points/${prev_point_hash}/sol"
    mkdir -p "$prev_sol_dir"
    cp "${source_parent%/}/${work_dir_name}/points/${prev_hash}/sol/"*.txt "$prev_sol_dir/"
  fi
}

run_with_retry() {
  local logfile="$1"
  shift
  set +e
  "$@" >"$logfile" 2>&1
  status=$?
  set -e
  if [[ "$status" -eq 0 ]]; then
    return 0
  fi

  if grep -Eq 'Could not open file .*partial/(pfmat|roots|path|path_tags|sing_lab)[0-9]+\.txt|Could not open file .*sol/sol[0-9]+\.txt|Could not open file .*input/boundary/bound[0-9]+\.txt' "$logfile"; then
    stage_retry_inputs_from_log "$logfile"
    "$@" >"$logfile" 2>&1
    return $?
  fi

  return "$status"
}

extract_time_stat() {
  local logfile="$1"
  local label="$2"
  awk -v label="$label" '
    $1 == label {
      gsub("m", "", $2);
      gsub("s", "", $3);
      printf "%.6f", ($2 * 60.0) + $3;
      found = 1;
      exit 0;
    }
    END {
      if (!found) {
        exit 1;
      }
    }
  ' "$logfile" 2>/dev/null
}

safe_extract_time_stat() {
  local logfile="$1"
  local label="$2"
  local value
  if value="$(extract_time_stat "$logfile" "$label")"; then
    printf "%s" "$value"
  else
    printf "nan"
  fi
}

ratio_or_nan() {
  awk -v num="$1" -v den="$2" 'BEGIN {
    if (num == "nan" || den == "nan" || den == 0) {
      printf "nan";
    } else {
      printf "%.3f", num / den;
    }
  }'
}

copy_mode_solution() {
  local logfile="$1"
  local destination="$2"
  local run_output
  local target_dir
  local outer_output

  run_output="$(extract_run_directory "$logfile")/output/sol.txt"
  target_dir="$(extract_target_directory "$logfile")"
  outer_output="${target_dir%/}/sol/sol.txt"

  if [[ -f "$run_output" ]]; then
    cp "$run_output" "$destination"
    return 0
  fi

  if [[ -f "$outer_output" ]]; then
    cp "$outer_output" "$destination"
    return 0
  fi

  echo "Missing solution output referenced by $logfile" >&2
  return 1
}

parse_precisions "$precisions_csv"

printf "Case: %s\n" "$card_name"
printf "Source parent: %s\n" "$source_parent"
printf "Stage root: %s\n" "$stage_parent"
printf "Target hash: %s\n" "$target_hash"
printf "Previous-run hash: %s\n" "$prev_hash"
printf "Epsilon slice: %d\n" "$eps_index"
printf "\n"
printf "%-6s %-6s %12s %12s %12s %12s %8s\n" \
  "prec" "match" "reg_std(s)" "reg_dc(s)" "sing_std(s)" "sing_dc(s)" "dc/std"
printf "%-6s %-6s %12s %12s %12s %12s %8s\n" \
  "----" "------" "----------" "---------" "-----------" "----------" "------"

for precision in "${parsed_precisions[@]}"; do
  precision_out_dir="${out_dir}/p${precision}"
  stage_card_path="${stage_card_dir}/${card_name}-p${precision}.txt"
  std_log="${precision_out_dir}/std.log"
  dc_log="${precision_out_dir}/dc.log"
  std_sol="${precision_out_dir}/std-sol.txt"
  dc_sol="${precision_out_dir}/dc-sol.txt"

  mkdir -p "$precision_out_dir"
  write_card_precision "$precision" "$card_src" "$stage_card_path"

  std_run_dir="${base_run_dir}-p${precision}-std/"
  dc_run_dir="${base_run_dir}-p${precision}-dc/"

  run_with_retry "$std_log" \
    "$prg" \
    -i "$stage_card_path" \
    --parent-dir "$stage_parent" \
    --run-dir "$std_run_dir" \
    --checkpoint 1 \
    --one-eps \
    -w 1 \
    -n "$nthreads"
  run_with_retry "$dc_log" \
    "$prg" \
    -i "$stage_card_path" \
    --parent-dir "$stage_parent" \
    --run-dir "$dc_run_dir" \
    --checkpoint 1 \
    --one-eps \
    -w 0 \
    -n "$nthreads" \
    --dc

  copy_mode_solution "$std_log" "$std_sol"
  copy_mode_solution "$dc_log" "$dc_sol"

  if diff -u "$std_sol" "$dc_sol" >"${precision_out_dir}/std-vs-dc.diff"; then
    match_status="PASS"
    rm -f "${precision_out_dir}/std-vs-dc.diff"
  else
    match_status="DIFF"
  fi

  reg_std="$(safe_extract_time_stat "$std_log" "regular:")"
  reg_dc="$(safe_extract_time_stat "$dc_log" "regular:")"
  sing_std="$(safe_extract_time_stat "$std_log" "singular:")"
  sing_dc="$(safe_extract_time_stat "$dc_log" "singular:")"
  dc_ratio="$(ratio_or_nan "$sing_dc" "$sing_std")"

  printf "%-6s %-6s %12s %12s %12s %12s %8s\n" \
    "$precision" "$match_status" "$reg_std" "$reg_dc" "$sing_std" "$sing_dc" "$dc_ratio"
done

printf "\nLogs and copied outputs: %s\n" "$out_dir"


#result on my laptop 

# prec   match    reg_std(s)    reg_dc(s)  sing_std(s)   sing_dc(s)   dc/std
# ----   ------   ----------    ---------  -----------   ----------   ------
# 16     PASS       1.074488     0.978081     6.248079     4.702897    0.753
# 32     PASS       2.489771     2.759341    20.772817    18.043828    0.869
# 64     PASS       7.544223     8.679063    54.151961    44.140573    0.815