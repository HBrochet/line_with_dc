#!/bin/bash

set -uo pipefail

export LC_NUMERIC=C

prg="./line"
parent_dir="check"
cards_dir="${parent_dir}/cards"
run_prefix="dc-bench"
timestamp="$(date +%Y%m%d_%H%M%S)"
out_dir="${cards_dir}/log/${run_prefix}_${timestamp}"
out_dir_overridden=0
build_first=0

default_cards=(
  "1L-3pt-full_ebr-ppt1"
  "1L-3pt-full_ppt1-ppt2"
  "1L-3pt-full_ppt1-ppt3"
  "1L-3pt-full_ppt3-ppt4"
  "1L-4pt_ebr-ppt1"
  "1L-4pt_ppt1-ppt2"
  "2L-2pt-full_ebr-ppt1"
  "2L-2pt-full_ppt1-ppt2"
  "2L-2pt-full_ppt1-ppt3"
  "2L-2pt-full_ppt3-ppt4"
  "1L-3pt-full_amf-ppt1"
  "1L-4pt_amf-ppt1"
  "1L-4pt_amf-ppt2"
  "2L-2pt-full_amf-ppt1"
  "2L-2pt-full_amf-ppt2"
)

usage() {
  cat <<'EOF'
Usage:
  ./benchmark_dc.sh [options] [card ...]

Options:
  --build               Build `line` before benchmarking.
  --parent-dir DIR      Parent directory passed to `line` (default: check).
  --cards-dir DIR       Directory containing the input cards (default: <parent-dir>/cards).
  --out-dir DIR         Directory where logs and result files are written.
  --run-prefix PREFIX   Prefix used for the per-card --run-dir values.
  -h, --help            Show this help.

Arguments:
  card                  Card basename (for example 1L-3pt-full_ebr-ppt1)
                        or an explicit path to a .txt card.

Notes:
  - With no positional cards, the script benchmarks the default `check/cards`
    suite in dependency-safe order.
  - For each card it runs:
      1. standard benchmark with `-w 0`
      2. augmented DC singular benchmark with `-w 0 --dc`
  - The human-readable outputs are compared with `diff -u`.
  - `dim`, `eta_deg`, and `blk_max` are read from the generated `partial/pfmat*.txt`
    files, so the benchmark does not require patching `line`.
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
  out_dir="${cards_dir}/log/${run_prefix}_${timestamp}"
fi

if [[ "$#" -gt 0 ]]; then
  cards=("$@")
else
  cards=("${default_cards[@]}")
fi

mkdir -p "$out_dir"

if [[ "$build_first" -eq 1 ]]; then
  if [[ "$(uname)" == "Darwin" ]]; then
    make USE_CLANG=yes
  else
    make
  fi
fi

if [[ ! -x "$prg" ]]; then
  echo "Executable not found: $prg" >&2
  echo "Build first with \`make\` or rerun with \`--build\`." >&2
  exit 1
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
  awk -F': *' '
    $1 == "work-dir" {
      print $2;
      exit 0;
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

printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %8s %10s %10s\n" \
  "card" "dim" "eta_deg" "blk_max" "eta_ord_max" "reg_pts" "sing_pts" "dc_ok" "reg_std" "reg_dc" "sing_std" "dc/std" "line_std" "line_dc"
printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %8s %10s %10s\n" \
  "----" "---" "-------" "-------" "-----------" "-------" "--------" "------" "-------" "------" "--------" "-------" "--------" "-------"

for card in "${cards[@]}"; do
  card_path="$(format_card_path "$card")"
  card_name="$(format_card_name "$card_path")"

  if [[ ! -f "$card_path" ]]; then
    printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %-6s %10s %10s %8s %10s %10s %8s %10s %8s %10s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "MISS" "MISS" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  workdir_name="$(card_workdir "$card_path")"
  if [[ -n "$workdir_name" && ! -d "${parent_dir}/${workdir_name}" ]]; then
    printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %-6s %10s %10s %8s %10s %10s %8s %10s %8s %10s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "NODATA" "NODATA" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    continue
  fi

  card_out_dir="${out_dir}/${card_name}"
  mkdir -p "$card_out_dir"

  run_dir="${run_prefix}-${card_name}/"
  std_log="${card_out_dir}/standard.log"
  std_init_log="${card_out_dir}/standard.init.log"
  dc_log="${card_out_dir}/dc.log"
  std_res="${card_out_dir}/standard.txt"
  dc_res="${card_out_dir}/dc.txt"
  dc_diff_file="${card_out_dir}/standard_vs_dc.diff"

  std_status=0
  dc_status=0

  run_line_with_auto_init "$std_log" "$std_init_log" \
    -i "$card_path" \
    --parent-dir "$parent_dir" \
    -w 0 \
    --run-dir "$run_dir" \
    --result-file "$std_res" || std_status=$?

  if [[ "$std_status" -ne 0 ]]; then
    printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "FAIL" "-" "-" "-" "-" "-" "-"
    continue
  fi

  run_line "$dc_log" \
    -i "$card_path" \
    --parent-dir "$parent_dir" \
    -w 0 \
    --run-dir "$run_dir" \
    --dc \
    --result-file "$dc_res" || dc_status=$?

  if [[ "$dc_status" -ne 0 ]]; then
    printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %8s %10s %10s\n" \
      "$card_name" "-" "-" "-" "-" "-" "-" "FAIL" "-" "-" "-" "-" "-" "-"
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

  printf "%-28s %5s %7s %7s %11s %7s %8s %-6s %10s %8s %10s %8s %10s %10s\n" \
    "$card_name" "$matrix_dim" "$max_eta_degree" "$max_block_size" "$max_eta_ord" "$regular_points" "$singular_points" "$dc_match_status" \
    "$reg_std" "$reg_dc" \
    "$sing_std" "$dc_ratio" \
    "$line_std" "$line_dc"
done

echo
echo "Logs and result files written to: $out_dir"

# results on my laptop: 
# Note that the DIFF is not relevant as the difference is very small
# On this benchmark, the gain comes from some reduction of redundent computation 
# and a save of memory allocation rather than from a different algorithmic method (when eta_deg < 32 DC actually performs similarly to the standart method)
 
# (base) hadrienbrochet@Mac line-dc-clean % ./benchmark_dc.sh

# card                           dim eta_deg blk_max eta_ord_max reg_pts sing_pts dc_ok     reg_std   reg_dc   sing_std   dc/std   line_std    line_dc
# ----                           --- ------- ------- ----------- ------- -------- ------    -------   ------   --------  -------   --------    -------
# 1L-3pt-full_ebr-ppt1             7       6       1         212       4        2 PASS     0.003085 0.003233   0.032745    0.948   1.826115   1.797922
# 1L-3pt-full_ppt1-ppt2            7       9       1         212       9        1 PASS     0.006262 0.006722   0.046268    0.795   2.244081   2.171912
# 1L-3pt-full_ppt1-ppt3            7       9       1         212      22        0 PASS     0.017078 0.017663        nan      nan   7.178527   7.369647
# 1L-3pt-full_ppt3-ppt4            7       9       1         212      12        2 DIFF     0.013964 0.013407   0.052630    0.934  12.590360  11.784621
# 1L-4pt_ebr-ppt1                  3       1       1         212       5        1 PASS     0.000854 0.000793   0.005306    1.372   0.232914   0.253777
# 1L-4pt_ppt1-ppt2                 3       2       1         212       7        2 PASS     0.000597 0.000665   0.010275    0.951   0.476880   0.466010
# 2L-2pt-full_ebr-ppt1             7      15       4         304       2        1 PASS     0.016916 0.017848   0.823965    0.627  22.278713  17.180422
# 2L-2pt-full_ppt1-ppt2            7       5       4         304      21        5 PASS     0.006854 0.007108   0.339674    0.516  35.620223  20.212997
# 2L-2pt-full_ppt1-ppt3            7      13       4         304       2        0 PASS     0.014707 0.014429        nan      nan   3.252462   3.315530
# 2L-2pt-full_ppt3-ppt4            7      12       4         304       5        1 DIFF     0.021838 0.021679   0.582136    0.663  59.555668  55.863955
# 1L-3pt-full_amf-ppt1             7       1       1         212       4        2 PASS     0.008416 0.008105   0.024842    0.968   1.730030   1.682840
# 1L-4pt_amf-ppt1                  6       1       1         212       4        2 PASS     0.006596 0.006729   0.032092    1.023   1.829385   1.852598
# 1L-4pt_amf-ppt2                  6       1       1         212       4        2 PASS     0.005896 0.006116   0.026716    0.990   1.576434   1.563692
# 2L-2pt-full_amf-ppt1             7       8       4         304       4        2 PASS     0.035138 0.038464   0.544620    0.588  24.780374  16.627918
# 2L-2pt-full_amf-ppt2             7       8       4         304       7        2 PASS     0.040308 0.039649   0.491974    0.473  25.572962  15.597108
