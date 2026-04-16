#!/bin/bash

set -uo pipefail

export LC_NUMERIC=C

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
prg="${script_dir}/line"
default_line_app_dir="${script_dir}/../line-app"
default_app_link_dir="${script_dir}/app"
staged_parent_root=""

if [[ -d "${default_line_app_dir}/cards" ]]; then
  parent_dir="${default_line_app_dir}"
  cards_dir="${default_line_app_dir}/cards"
elif [[ -d "${default_app_link_dir}/cards" ]]; then
  parent_dir="${default_app_link_dir}"
  cards_dir="${default_app_link_dir}/cards"
else
  parent_dir="${default_app_link_dir}"
  cards_dir="${script_dir}/test"
fi

run_prefix="dc-bench-test"
timestamp="$(date +%Y%m%d_%H%M%S)"
out_dir="${script_dir}/benchmark-log/${run_prefix}_${timestamp}"
out_dir_overridden=0
build_first=0

usage() {
  cat <<'EOF'
Usage:
  ./benchmark_test.sh [options] [card ...]

Options:
  --build               Build `line` before benchmarking.
  --parent-dir DIR      Parent directory passed to `line`
                        (default: auto-detect ../line-app, then app).
  --cards-dir DIR       Directory containing the input cards
                        (default: auto-detect ../line-app/cards, then app/cards,
                        then local test).
  --out-dir DIR         Directory where logs and result files are written
                        (default: benchmark-log/<run-prefix>_<timestamp>).
  --run-prefix PREFIX   Prefix used for the per-card --run-dir values.
  -h, --help            Show this help.

Arguments:
  card                  Card basename (for example 2L-4pt_amf-NSP)
                        or an explicit path to a .txt card.

Notes:
  - With no positional cards, the script benchmarks every `.txt` card found
    directly under `--cards-dir`, in sorted order.
  - This script is intended for the broader example suite shipped in the
    sibling `line-app` checkout. If that checkout is unavailable, it falls
    back to `app/cards` and then to the local `test/` cards.
  - For each card it runs:
      1. standard benchmark with `-w 0`
      2. augmented DC singular benchmark with `-w 0 --dc`
  - The human-readable outputs are compared with `diff -u`.
  - If a work directory under `--parent-dir` is not writable, the script
    stages a writable copy under `--out-dir` and runs the benchmark there.
  - `dim`, `eta_deg`, and `blk_max` are read from the generated
    `partial/pfmat*.txt` files, so the benchmark does not require patching
    `line`.
EOF
}

while [[ "$#" -gt 0 ]]; do
  case "$1" in
    --build)
      build_first=1
      shift
      ;;
    --parent-dir)
      parent_dir="$2"
      shift 2
      ;;
    --cards-dir)
      cards_dir="$2"
      shift 2
      ;;
    --out-dir)
      out_dir="$2"
      out_dir_overridden=1
      shift 2
      ;;
    --run-prefix)
      run_prefix="$2"
      shift 2
      ;;
    -h|--help)
      usage
      exit 0
      ;;
    --)
      shift
      break
      ;;
    -*)
      echo "Unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
    *)
      break
      ;;
  esac
done

if [[ "$out_dir_overridden" -eq 0 ]]; then
  out_dir="${script_dir}/benchmark-log/${run_prefix}_${timestamp}"
fi

staged_parent_root="${out_dir}/parent-dir"

discover_cards() {
  local dir="$1"
  local discovered=()
  local card_path

  if [[ ! -d "$dir" ]]; then
    echo "Cards directory not found: $dir" >&2
    exit 1
  fi

  while IFS= read -r card_path; do
    discovered+=("$card_path")
  done < <(find "$dir" -maxdepth 1 -type f -name '*.txt' | sort)

  if [[ "${#discovered[@]}" -eq 0 ]]; then
    echo "No .txt cards found in: $dir" >&2
    exit 1
  fi

  printf '%s\n' "${discovered[@]}"
}

if [[ "$#" -gt 0 ]]; then
  cards=("$@")
else
  cards=()
  while IFS= read -r card_path; do
    cards+=("$card_path")
  done < <(discover_cards "$cards_dir")
fi

mkdir -p "$out_dir"

if [[ "$build_first" -eq 1 ]]; then
  if [[ "$(uname)" == "Darwin" ]]; then
    make -C "$script_dir" USE_CLANG=yes
  else
    make -C "$script_dir"
  fi
fi

if [[ ! -x "$prg" ]]; then
  echo "Executable not found: $prg" >&2
  echo "Build first with \`make\` or rerun with \`--build\`." >&2
  exit 1
fi

if [[ ! -d "$parent_dir" ]]; then
  echo "Parent directory not found: $parent_dir" >&2
  echo "Pass \`--parent-dir /path/to/line-app\` or create an \`app\` symlink in the LINE repo." >&2
  exit 1
fi

kira_available=0
if command -v kira >/dev/null 2>&1; then
  kira_available=1
fi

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

extract_matrix_dim() {
  local logfile="$1"
  awk '
    $1 == "number" && $2 == "of" && $3 == "MIs:" {
      print $4;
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

safe_extract_matrix_dim() {
  local logfile="$1"
  local value
  if value="$(extract_matrix_dim "$logfile")"; then
    printf "%s" "$value"
  else
    printf "%s" "-"
  fi
}

extract_path_point_counts() {
  local logfile="$1"
  awk '
    $1 == "-" && $3 == "path" && $4 == "points:" {
      regular = $5;
      singular = $7;
      gsub(",", "", regular);
      printf "%s %s\n", regular, singular;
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

safe_extract_path_point_counts() {
  local logfile="$1"
  local value
  if value="$(extract_path_point_counts "$logfile")"; then
    printf "%s" "$value"
  else
    printf "%s %s" "-" "-"
  fi
}

extract_max_eta_ord() {
  local logfile="$1"
  awk '
    BEGIN {
      conv_ord_incr = 1.15;
      have_initial = 0;
      global_eta = 0;
      segment_eta = 0;
      max_eta = 0;
      segment_kind = "";
    }

    /eta_ord = [0-9]+/ {
      if (!have_initial) {
        line = $0;
        sub(/^.*eta_ord = /, "", line);
        sub(/[^0-9].*$/, "", line);
        global_eta = line + 0;
        segment_eta = global_eta;
        max_eta = global_eta;
        have_initial = 1;
      }
    }

    /regular propagation\.\.\./ {
      if (have_initial) {
        segment_kind = "regular";
        segment_eta = global_eta;
        if (segment_eta > max_eta) {
          max_eta = segment_eta;
        }
      }
    }

    /singular propagation at infinity\.\.\./ || /singular propagation\.\.\./ {
      if (have_initial) {
        segment_kind = "singular";
        segment_eta = global_eta;
        if (segment_eta > max_eta) {
          max_eta = segment_eta;
        }
      }
    }

    /WARNING: eta orders should be increased by a factor/ {
      if (have_initial) {
        line = $0;
        sub(/^.*WARNING: eta orders should be increased by a factor /, "", line);
        sub(/[^0-9.eE+-].*$/, "", line);
        factor = line + 0.0;
        if (segment_eta == 0) {
          segment_eta = global_eta;
        }
        segment_eta = int(segment_eta * factor * conv_ord_incr);
        if (segment_eta > max_eta) {
          max_eta = segment_eta;
        }
        if (segment_kind == "singular") {
          global_eta = segment_eta;
        }
      }
    }

    END {
      if (have_initial) {
        print max_eta;
      } else {
        exit 1;
      }
    }
  ' "$logfile" 2>/dev/null
}

safe_extract_max_eta_ord() {
  local logfile="$1"
  local value
  if value="$(extract_max_eta_ord "$logfile")"; then
    printf "%s" "$value"
  else
    printf "%s" "-"
  fi
}

extract_run_directory() {
  local logfile="$1"
  awk -F': ' '
    $1 == "run directory" {
      print $2;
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

scan_pfmat_file_metrics() {
  local pfmat_file="$1"
  local dim="$2"
  awk -v dim="$dim" '
    BEGIN {
      for (i = 0; i < dim; i++) {
        tmpprof[i] = i;
      }
      state = "vdeg";
      entry = 0;
      max_deg = -1;
    }

    /^$/ { next; }

    state == "vdeg" {
      vdeg = $0 + 0;
      row = int(entry / dim);
      col = entry % dim;
      if (vdeg > max_deg) {
        max_deg = vdeg;
      }
      if (vdeg != -1 && col > tmpprof[row]) {
        tmpprof[row] = col;
      }
      if (vdeg == -1) {
        entry++;
      } else {
        state = "num_deg";
      }
      next;
    }

    state == "num_deg" {
      state = "den_deg";
      next;
    }

    state == "den_deg" {
      state = "nroots";
      next;
    }

    state == "nroots" {
      nroots = $0 + 0;
      coeff_left = vdeg + 1;
      mult_left = nroots;
      if (coeff_left > 0) {
        state = "coeffs";
      } else if (mult_left > 0) {
        state = "mults";
      } else {
        state = "vdeg";
        entry++;
      }
      next;
    }

    state == "coeffs" {
      coeff_left--;
      if (coeff_left == 0) {
        if (mult_left > 0) {
          state = "mults";
        } else {
          state = "vdeg";
          entry++;
        }
      }
      next;
    }

    state == "mults" {
      mult_left--;
      if (mult_left == 0) {
        state = "vdeg";
        entry++;
      }
      next;
    }

    END {
      block_start = 0;
      col_idx_max = 0;
      max_block = 0;
      for (i = 0; i < dim; i++) {
        if (tmpprof[i] > col_idx_max) {
          col_idx_max = tmpprof[i];
        }
        if (i == col_idx_max) {
          block_len = col_idx_max - block_start + 1;
          if (block_len > max_block) {
            max_block = block_len;
          }
          block_start = i + 1;
        }
      }
      printf "%d %d\n", max_deg, max_block;
    }
  ' "$pfmat_file"
}

scan_run_pfmat_metrics() {
  local run_dir="$1"
  local dim="$2"
  local partial_dir="${run_dir%/}/partial"
  local pfmat_file
  local file_deg
  local file_block
  local max_deg=-1
  local max_block=0

  if [[ ! -d "$partial_dir" ]]; then
    printf "%s %s" "-" "-"
    return
  fi

  while IFS= read -r pfmat_file; do
    read -r file_deg file_block <<<"$(scan_pfmat_file_metrics "$pfmat_file" "$dim")"
    if [[ "$file_deg" -gt "$max_deg" ]]; then
      max_deg="$file_deg"
    fi
    if [[ "$file_block" -gt "$max_block" ]]; then
      max_block="$file_block"
    fi
  done < <(find "$partial_dir" -name 'pfmat*.txt' | sort)

  if [[ "$max_deg" -lt 0 || "$max_block" -le 0 ]]; then
    printf "%s %s" "-" "-"
  else
    printf "%s %s" "$max_deg" "$max_block"
  fi
}

ratio_or_nan() {
  awk -v num="$1" -v den="$2" 'BEGIN {
    if (den == 0 || den == "nan" || num == "nan") {
      printf "nan";
    } else {
      printf "%.3f", num / den;
    }
  }'
}

format_card_path() {
  local card="$1"
  if [[ "$card" == *.txt || "$card" == */* ]]; then
    printf "%s" "$card"
  else
    printf "%s/%s.txt" "$cards_dir" "$card"
  fi
}

format_card_name() {
  local card="$1"
  local base
  base="$(basename "$card")"
  printf "%s" "${base%.txt}"
}

card_workdir() {
  local card_path="$1"
  awk '
    /^[[:space:]]*work-dir[[:space:]]*:/ {
      line = $0;
      sub(/^[[:space:]]*work-dir[[:space:]]*:[[:space:]]*/, "", line);
      sub(/[[:space:]]*#.*/, "", line);
      gsub(/^[[:space:]]+|[[:space:]]+$/, "", line);
      print line;
      exit 0;
    }
  ' "$card_path"
}

card_uses_amflow() {
  local card_path="$1"
  awk '
    /^[[:space:]]*exit-sing[[:space:]]*:/ {
      line = $0;
      sub(/^[[:space:]]*exit-sing[[:space:]]*:[[:space:]]*/, "", line);
      sub(/[[:space:]]*#.*/, "", line);
      gsub(/^[[:space:]]+|[[:space:]]+$/, "", line);
      if (line == "-1") {
        found = 1;
        exit 0;
      }
    }
    END {
      exit(found ? 0 : 1);
    }
  ' "$card_path"
}

run_line() {
  local logfile="$1"
  shift
  "$prg" "$@" >"$logfile" 2>&1
}

missing_reference_failure() {
  local logfile="$1"
  grep -q "Failed to open file for line count:" "$logfile"
}

run_line_with_auto_init() {
  local compare_log="$1"
  local init_log="$2"
  shift 2

  local -a compare_args=("$@")
  local -a init_args=()
  local status=0
  local idx=0

  run_line "$compare_log" "${compare_args[@]}" || status=$?
  if [[ "$status" -eq 0 ]]; then
    return 0
  fi

  if ! missing_reference_failure "$compare_log"; then
    return "$status"
  fi

  while [[ "$idx" -lt "${#compare_args[@]}" ]]; do
    if [[ "${compare_args[$idx]}" == "-w" || "${compare_args[$idx]}" == "--write" ]]; then
      init_args+=("${compare_args[$idx]}" "1")
      idx=$((idx + 2))
    else
      init_args+=("${compare_args[$idx]}")
      idx=$((idx + 1))
    fi
  done

  run_line "$init_log" "${init_args[@]}" || return $?
  run_line "$compare_log" "${compare_args[@]}"
}

workdir_is_writable() {
  local workdir_path="$1"
  local cache_dir="${workdir_path}/cache"

  if [[ -d "$cache_dir" ]]; then
    [[ -w "$cache_dir" ]]
    return $?
  fi

  [[ -w "$workdir_path" ]]
}

prepare_card_parent_dir() {
  local source_parent_dir="$1"
  local workdir_name="$2"
  local source_workdir="${source_parent_dir}/${workdir_name}"
  local staged_workdir="${staged_parent_root}/${workdir_name}"

  if workdir_is_writable "$source_workdir"; then
    printf "%s" "$source_parent_dir"
    return 0
  fi

  if [[ ! -d "$staged_workdir" ]]; then
    mkdir -p "$(dirname "$staged_workdir")"
    cp -R "$source_workdir" "$staged_workdir"
  fi

  printf "%s" "$staged_parent_root"
}

printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
  "card" "dim" "eta_deg" "blk_max" "eta_ord_max" "reg_pts" "sing_pts" "dc_ok" "reg_std" "reg_dc" "sing_std" "sing_dc" "dc/std" "line_std" "line_dc"
printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
  "----" "---" "-------" "-------" "-----------" "-------" "--------" "------" "-------" "------" "--------" "--------" "-------" "--------" "-------"

for card in "${cards[@]}"; do
  card_path="$(format_card_path "$card")"
  card_name="$(format_card_name "$card_path")"

  if [[ ! -f "$card_path" ]]; then
    printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "MISS" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  workdir_name="$(card_workdir "$card_path")"
  if [[ -z "$workdir_name" || ! -d "${parent_dir}/${workdir_name}" ]]; then
    printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "NODATA" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  if [[ "$kira_available" -eq 0 ]] && card_uses_amflow "$card_path"; then
    printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "NOKIRA" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  card_out_dir="${out_dir}/${card_name}"
  mkdir -p "$card_out_dir"

  card_parent_dir="$(prepare_card_parent_dir "$parent_dir" "$workdir_name")"
  run_dir="${run_prefix}-${card_name}/"
  std_log="${card_out_dir}/standard.log"
  std_init_log="${card_out_dir}/standard.init.log"
  dc_log="${card_out_dir}/dc.log"
  std_res="${card_out_dir}/standard.txt"
  dc_res="${card_out_dir}/dc.txt"
  dc_diff_file="${card_out_dir}/standard_vs_aug_dc.diff"

  std_status=0
  dc_status=0

  run_line_with_auto_init "$std_log" "$std_init_log" \
    -i "$card_path" \
    --parent-dir "$card_parent_dir" \
    -w 0 \
    --run-dir "$run_dir" \
    --result-file "$std_res" || std_status=$?

  if [[ "$std_status" -ne 0 ]]; then
    printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "FAIL" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  run_line "$dc_log" \
    -i "$card_path" \
    --parent-dir "$card_parent_dir" \
    -w 0 \
    --run-dir "$run_dir" \
    --dc \
    --result-file "$dc_res" || dc_status=$?

  if [[ "$dc_status" -ne 0 ]]; then
    printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "FAIL" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  if diff -u "$std_res" "$dc_res" >"$dc_diff_file"; then
    dc_match_status="PASS"
    rm -f "$dc_diff_file"
  else
    dc_match_status="DIFF"
  fi

  reg_std="$(safe_extract_time_stat "$std_log" "regular:")"
  reg_dc="$(safe_extract_time_stat "$dc_log" "regular:")"
  sing_std="$(safe_extract_time_stat "$std_log" "singular:")"
  sing_dc="$(safe_extract_time_stat "$dc_log" "singular:")"
  line_std="$(safe_extract_time_stat "$std_log" "LINE:")"
  line_dc="$(safe_extract_time_stat "$dc_log" "LINE:")"
  matrix_dim="$(safe_extract_matrix_dim "$std_log")"
  max_eta_ord="$(safe_extract_max_eta_ord "$std_log")"
  read -r regular_points singular_points <<<"$(safe_extract_path_point_counts "$std_log")"
  run_dir_full="$(extract_run_directory "$std_log" 2>/dev/null || true)"
  if [[ "$matrix_dim" != "-" && -n "$run_dir_full" ]]; then
    read -r max_eta_degree max_block_size <<<"$(scan_run_pfmat_metrics "$run_dir_full" "$matrix_dim")"
  else
    max_eta_degree="-"
    max_block_size="-"
  fi

  dc_ratio="$(ratio_or_nan "$sing_dc" "$sing_std")"

  printf "%-32s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %10s %8s %10s %10s\n" \
    "$card_name" "$matrix_dim" "$max_eta_degree" "$max_block_size" "$max_eta_ord" "$regular_points" "$singular_points" "$dc_match_status" \
    "$reg_std" "$reg_dc" \
    "$sing_std" "$sing_dc" "$dc_ratio" \
    "$line_std" "$line_dc"
done

echo
echo "Logs and result files written to: $out_dir"



# (base) hadrienbrochet@Mac line-dc-clean % ./benchmark_test.sh                                
# card                               dim eta_deg blk_max eta_ord_max reg_pts sing_pts dc_ok     reg_std   reg_dc   sing_std   dc/std   line_std    line_dc
# ----                               --- ------- ------- ----------- ------- -------- ------    -------   ------   --------  -------   --------    -------
# 1L-3pt-full_NSP-pt1                  7       9       1         216      54        4 PASS     0.005489 0.005683   0.032052    0.894   6.985405   6.907405
# 1L-3pt-full_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-3pt-full_ebr-ppt1                 7       6       1         212       4        2 PASS     0.002130 0.002204   0.021778    0.929   1.243666   1.166227
# 1L-3pt-full_ebr                      7       1       1         216       1        1 PASS     0.000000 0.000000   0.008645    1.152   0.207680   0.229950
# 1L-3pt-full_ppt1-ppt2                -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-3pt-full_ppt1-ppt3                -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-3pt-full_ppt3-ppt4                -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-3pt-full_pt1-pt2                  7       4       1         216       5        3 PASS     0.000715 0.000670   0.012948    0.915   0.730688   0.666960
# 1L-3pt-full_pt2-pt3                  7       8       1         216       4        1 DIFF     0.003093 0.003247   0.012846    1.088   1.767383   1.759189
# 1L-4pt_amf-ppt1                      -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-4pt_amf-ppt2                      -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 1L-4pt_ebr-ppt1                      3       1       1         212       5        1 PASS     0.000386 0.000411   0.002974    1.107   0.126586   0.122222
# 1L-4pt_ppt1-ppt2                     3       2       1         212       7        2 PASS     0.000408 0.000414   0.006362    0.969   0.327189   0.295613
# 2L-2pt-full_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-2pt-full_amf-ppt2                 -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-2pt-full_amf-pt0                  -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-2pt-full_ebr-ppt1                 7      15       4         304       2        1 PASS     0.009782 0.010026   0.463404    0.578  12.553587   8.861923
# 2L-2pt-full_ebr-pt0                  7      14       4         308       4        1 PASS     0.014262 0.014145   0.457969    0.584  11.334844   8.045368
# 2L-2pt-full_ebr                      7       5       4         308       1        1 PASS     0.000000 0.000000   0.203477    0.479   5.175927   3.313485
# 2L-2pt-full_ppt1-ppt2                7       5       4         304      21        5 PASS     0.004063 0.004115   0.202652    0.518  21.307188  12.027049
# 2L-2pt-full_ppt1-ppt3                7      13       4         304       2        0 PASS     0.008044 0.008148        nan      nan   1.798627   1.757259
# 2L-2pt-full_ppt3-ppt4                7      12       4         304       5        1 DIFF     0.011474 0.011542   0.295915    0.683  30.165267  28.365420
# 2L-2pt-full_pt0-pt1                  7      11       4         308       8        1 PASS     0.011799 0.012029   0.391655    0.596   9.472827   6.800527
# 2L-3pt-b_amf-ppt1                    -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-3pt-b_amf-ppt2                    -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-3pt-b_amf-pt2                     -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-3pt-b_ppt1-ppt2                  16       9       2         304       5        1 PASS     0.017206 0.017894   0.318352    0.770   9.284714   7.898134
# 2L-3pt-b_ppt2-ppt3                  16       4       2         304       7        2 PASS     0.010606 0.011043   0.203691    0.853   9.318451   8.232502
# 2L-4pt-ml-m_NSP-pt2                 32      19       4         308      56        6 PASS     0.113886 0.114395   0.853629    0.654 199.175118 169.563319
# 2L-4pt-ml-m_NSP-ptml                32      12       4         308      25        6 PASS     2.196927 0.089955   0.969224    0.775 1034.575530 116.727471
# 2L-4pt-ml-m_NSPIm-m0                32      12       4         308      10        1 PASS     0.171524 0.172022   1.276500    0.776  52.700975  47.892807
# 2L-4pt-ml-m_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-ml-m_amf-ppt2                 -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-ml-m_ebr-Im                  32      12       4         308      10        1 PASS     0.207520 0.209220   0.982886    0.902  55.341367  53.987958
# 2L-4pt-ml-m_ebr-ppt1                32      12       4         304       4        1 PASS     0.053909 0.055062   0.557882    0.726  16.541883  13.734034
# 2L-4pt-ml-m_ebr                     32      12       4         308       1        1 PASS     0.000000 0.000000   0.571777    0.818  11.364925   9.858380
# 2L-4pt-ml-m_ppt1-ppt2               32      19       4         304      18        4 PASS     0.091519 0.092482   1.044153    0.688 114.752340  90.150152
# 2L-4pt-ml-m_ppt2-ppt3               32      12       4         304       7        2 PASS     0.071655 0.071781   0.875177    0.687  44.332895  33.898796
# 2L-4pt-np-1m-2_amf-bpt1              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt2              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt3              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt4              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt5              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt6              -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_bpt1-bpt2             -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_bpt3-bpt4             -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m-2_bpt5-bpt6             -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m_amf-ppt1                -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m_amf-ppt2                -       -       -           -       -        - FAIL            -        -          -        -          -          -
# 2L-4pt-np-1m_ppt1-ppt2              55      22       4         304      26        6 PASS     0.323256 0.413705   3.006540    1.323 872.440465 688.971989

# Logs and result files written to: /Users/hadrienbrochet/git/line-dc-clean/benchmark-log/dc-bench-test_20260414_161433

#second 

# (base) hadrienbrochet@Mac line-dc-clean % ./benchmark_test.sh                                      
# card                               dim eta_deg blk_max eta_ord_max reg_pts sing_pts dc_ok     reg_std   reg_dc   sing_std    sing_dc   dc/std   line_std    line_dc
# ----                               --- ------- ------- ----------- ------- -------- ------    -------   ------   --------   --------  -------   --------    -------
# 1L-3pt-full_NSP-pt1                  7       9       1         216      54        4 PASS     0.005163 0.005427   0.030055   0.027014    0.899   6.560645   6.574605
# 1L-3pt-full_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 1L-3pt-full_ebr-ppt1                 7       6       1         212       4        2 PASS     0.002100 0.002159   0.021013   0.019249    0.916   1.195049   1.123292
# 1L-3pt-full_ebr                      7       1       1         216       1        1 PASS     0.000000 0.000000   0.008297   0.008670    1.045   0.198473   0.198640
# 1L-3pt-full_ppt1-ppt2                7       9       1         212       9        1 PASS     0.004180 0.004307   0.029528   0.025166    0.852   1.461812   1.389364
# 1L-3pt-full_ppt1-ppt3                7       9       1         212      22        0 PASS     0.010897 0.011250        nan        nan      nan   4.587408   4.701626
# 1L-3pt-full_ppt3-ppt4                7       9       1         212      12        2 DIFF     0.008278 0.008436   0.030332   0.030226    0.997   7.259959   7.267606
# 1L-3pt-full_pt1-pt2                  7       4       1         216       5        3 PASS     0.000640 0.000662   0.011943   0.011556    0.968   0.670639   0.649688
# 1L-3pt-full_pt2-pt3                  7       8       1         216       4        1 DIFF     0.003036 0.003204   0.012503   0.012937    1.035   1.683247   1.690583
# 1L-4pt_amf-ppt1                      -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 1L-4pt_amf-ppt2                      -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 1L-4pt_ebr-ppt1                      3       1       1         212       5        1 PASS     0.000374 0.000398   0.002768   0.003109    1.123   0.114409   0.115247
# 1L-4pt_ppt1-ppt2                     3       2       1         212       7        2 PASS     0.000363 0.000404   0.005658   0.005726    1.012   0.273333   0.275253
# 2L-2pt-full_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-2pt-full_amf-ppt2                 -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-2pt-full_amf-pt0                  -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-2pt-full_ebr-ppt1                 7      15       4         304       2        1 PASS     0.009411 0.009484   0.447483   0.260294    0.582  12.122613   8.539607
# 2L-2pt-full_ebr-pt0                  7      14       4         308       4        1 PASS     0.013706 0.013821   0.444333   0.259389    0.584  10.935851   7.772241
# 2L-2pt-full_ebr                      7       5       4         308       1        1 PASS     0.000000 0.000000   0.196180   0.093412    0.476   4.973835   3.206756
# 2L-2pt-full_ppt1-ppt2                7       5       4         304      21        5 PASS     0.003957 0.003953   0.197933   0.096035    0.485  20.741923  11.044889
# 2L-2pt-full_ppt1-ppt3                7      13       4         304       2        0 PASS     0.008014 0.008011        nan        nan      nan   1.765334   1.690953
# 2L-2pt-full_ppt3-ppt4                7      12       4         304       5        1 DIFF     0.011142 0.011327   0.280640   0.195296    0.696  29.040894  27.418669
# 2L-2pt-full_pt0-pt1                  7      11       4         308       8        1 PASS     0.011435 0.011674   0.380467   0.224413    0.590   9.201232   6.540573
# 2L-3pt-b_amf-ppt1                    -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-3pt-b_amf-ppt2                    -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-3pt-b_amf-pt2                     -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-3pt-b_ppt1-ppt2                  16       9       2         304       5        1 PASS     0.017092 0.017444   0.307162   0.234814    0.764   8.961461   7.589370
# 2L-3pt-b_ppt2-ppt3                  16       4       2         304       7        2 PASS     0.010335 0.010678   0.195011   0.167569    0.859   8.947710   7.919382
# 2L-4pt-ml-m_NSP-pt2                 32      19       4         308      56        6 PASS     0.110093 0.110939   0.821273   0.540637    0.658 192.082982 164.247725
# 2L-4pt-ml-m_NSP-ptml                32      12       4         308      25        6 PASS     0.067823 0.068855   0.692973   0.492420    0.711 100.927956  80.930568
# 2L-4pt-ml-m_NSPIm-m0                32      12       4         308      10        1 PASS     0.165298 0.167565   1.234603   0.962998    0.780  50.853947  46.591704
# 2L-4pt-ml-m_amf-ppt1                 -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-ml-m_amf-ppt2                 -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-ml-m_ebr-Im                  32      12       4         308      10        1 PASS     0.200883 0.201532   0.946813   0.849942    0.898  53.439357  51.881339
# 2L-4pt-ml-m_ebr-ppt1                32      12       4         304       4        1 PASS     0.057534 0.082552  47.963525   0.609469    0.013 917.587538  20.565923
# 2L-4pt-ml-m_ebr                     32      12       4         308       1        1 PASS     0.000000 0.000000   0.752563   0.570780    0.758  14.912103  11.885659
# 2L-4pt-ml-m_ppt1-ppt2               32      19       4         304      18        4 PASS     0.113247 2.740200  13.136278  12.660178    0.964 1041.837463 1903.578429
# 2L-4pt-ml-m_ppt2-ppt3               32      12       4         304       7        2 PASS     0.086882 6.849028  24.735010   0.690768    0.028 953.299684 938.845815
# 2L-4pt-np-1m-2_amf-bpt1              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt2              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt3              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt4              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt5              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_amf-bpt6              -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m-2_bpt1-bpt2            54      36       5         304       8        2 PASS     0.471886 0.486327   3.212215   2.374734    0.739 2702.249976 3500.980546
# 2L-4pt-np-1m-2_bpt3-bpt4            54      40       5         304       2        1 PASS     0.000000 0.000000   2.714304   1.789553    0.659 677.636027 602.073094
# 2L-4pt-np-1m-2_bpt5-bpt6            54      52       5         304       4        1 PASS     0.633810 0.682178  98.694407   3.097115    0.031 24716.491243 12509.358835
# 2L-4pt-np-1m_amf-ppt1                -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m_amf-ppt2                -       -       -           -       -        - FAIL            -        -          -          -        -          -          -
# 2L-4pt-np-1m_ppt1-ppt2              55      22       4         304      26        6 PASS     0.323256 0.413705   3.006540    1.323 872.440465 688.971989
