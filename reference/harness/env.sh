#!/bin/bash
# Sourced by the build and run scripts of the harness. Sets, from environment variables:
#   SMSIM_FORTRAN_DIR  Boore's SMSIM folder (source_code, run_ena, params_and_pars_files)
#   EXSIM_FORTRAN_DIR  Boore's EXSIM_DMB folder (exsim_dmb.for, run_check)
#   GFORTRAN           path of the gfortran executable (default: gfortran on PATH)
#   PYTHON             Python used by the scripts that make cases (default: python)
# When SMSIM_FORTRAN_DIR or EXSIM_FORTRAN_DIR is not set, the folders <repository>/fortran/smsim (exsim_dmb) and
# <repository>/../05_boore_software/smsim (exsim_dmb) are tried. Scripts call smsim_dir or exsim_dir, which stop with a
# message that names the variable when the folder is absent.
_ENV_HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
_REPO="$(cd "$_ENV_HERE/../.." && pwd)"

_find_dir() {  # _find_dir VARNAME subfolder
  local var="$1" sub="$2" val="${!1:-}"
  if [ -n "$val" ]; then echo "$val"; return; fi
  for d in "$_REPO/fortran/$sub" "$_REPO/../05_boore_software/$sub"; do
    if [ -d "$d" ]; then (cd "$d" && pwd); return; fi
  done
  echo "$_REPO/fortran/$sub"
}

smsim_dir() {
  local d; d="$(_find_dir SMSIM_FORTRAN_DIR smsim)"
  [ -d "$d/source_code" ] || { echo "SMSIM_FORTRAN_DIR: $d has no source_code folder. Set SMSIM_FORTRAN_DIR to Boore's smsim folder." >&2; exit 1; }
  echo "$d"
}

exsim_dir() {
  local d; d="$(_find_dir EXSIM_FORTRAN_DIR exsim_dmb)"
  [ -f "$d/exsim_dmb.for" ] || { echo "EXSIM_FORTRAN_DIR: $d has no exsim_dmb.for. Set EXSIM_FORTRAN_DIR to Boore's exsim_dmb folder." >&2; exit 1; }
  echo "$d"
}

GFORTRAN="${GFORTRAN:-$(command -v gfortran || true)}"
if [ -z "$GFORTRAN" ]; then
  echo "gfortran not found: set the environment variable GFORTRAN to the path of gfortran." >&2
  exit 1
fi
GF_BIN="$(dirname "$GFORTRAN")"
export PATH="$GF_BIN:$PATH"
PYTHON="${PYTHON:-python}"
export GFORTRAN PYTHON

# ---------------------------------------------------------------------------------------------------------------
# Relative paths. gfortran stores the file names it is given in the executable and prints them in run-time error
# messages ("At line 114 of file ..."). The function below replaces the command gfortran in every script that
# sources this file. It calls the compiler from the repository folder, with every path given relative to it.
# The original SMSIM and EXSIM sources are read from copies in build/smsim_src and build/exsim_src, which the function
# makes from SMSIM_FORTRAN_DIR/source_code and EXSIM_FORTRAN_DIR (copies are never edited by hand and build/ is not
# published). A message therefore shows a path such as reference/harness/build/smsim_src/a_ts_drvr.for.
# ---------------------------------------------------------------------------------------------------------------
_REPO_M="$(cygpath -m "$_REPO" 2>/dev/null || echo "$_REPO")"
_mixed() { local r; r="$(realpath -m -- "$1")"; cygpath -m "$r" 2>/dev/null || echo "$r"; }
_MIRROR_REL="reference/harness/build"

sync_sources() {   # copy the original sources into the repository build folder (once per shell)
  [ -n "${_SRC_SYNCED:-}" ] && return
  local s e
  s="$(smsim_dir)" || exit 1
  mkdir -p "$_REPO/$_MIRROR_REL/smsim_src"
  cp -p -u "$s/source_code/"* "$_REPO/$_MIRROR_REL/smsim_src/"
  _SMSIM_M="$(_mixed "$s/source_code")"
  e="$(_find_dir EXSIM_FORTRAN_DIR exsim_dmb)"
  if [ -f "$e/exsim_dmb.for" ]; then
    mkdir -p "$_REPO/$_MIRROR_REL/exsim_src"
    cp -p -u "$e/"*.for "$e/"*.fi "$_REPO/$_MIRROR_REL/exsim_src/" 2>/dev/null || true
    _EXSIM_M="$(_mixed "$e")"
  fi
  _SRC_SYNCED=1
}

_relpath() {       # _relpath <path as given>: the path relative to the repository folder
  local p; p="$(_mixed "$1")"
  case "$p" in
    "$_SMSIM_M") echo "$_MIRROR_REL/smsim_src" ;;
    "$_SMSIM_M"/*) echo "$_MIRROR_REL/smsim_src/${p#"$_SMSIM_M"/}" ;;
    "${_EXSIM_M:-@@none@@}") echo "$_MIRROR_REL/exsim_src" ;;
    "${_EXSIM_M:-@@none@@}"/*) echo "$_MIRROR_REL/exsim_src/${p#"$_EXSIM_M"/}" ;;
    "$_REPO_M") echo "." ;;
    "$_REPO_M"/*) echo "${p#"$_REPO_M"/}" ;;
    *) echo "gfortran wrapper: path outside the repository and the Fortran sources: $p" >&2; echo "$p" ;;
  esac
}

gfortran() {
  sync_sources
  local args=() a nxt=0
  for a in "$@"; do
    if [ "$nxt" = 1 ]; then args+=("$(_relpath "$a")"); nxt=0; continue; fi
    case "$a" in
      -o) args+=("$a"); nxt=1 ;;
      -I*) args+=("-I$(_relpath "${a#-I}")") ;;
      -*) args+=("$a") ;;
      *) args+=("$(_relpath "$a")") ;;
    esac
  done
  (cd "$_REPO" && command "$GFORTRAN" "${args[@]}")
}
