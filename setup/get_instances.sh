#!/usr/bin/env bash
# Usage: get_instances.sh [data_dir] [skip_download=0/1] [all / miplib2017 / miplib2010 / miplib2003 / miplib3 / miplib2 / coral / neos] [echo]
#   data_dir       where each set goes, as <data_dir>/<set>/ (default: <vpc>/data/instances/original);
#                  a relative path is taken from the current folder, and nothing else depends on it
#   <vpc> is $VPC_DIR if set, otherwise the folder above this script; neos is copied from
#   <vpc>/data/instances/original/neos
#   skip_download  0 (default): download each archive into data_dir, then unpack it
#                  1: do not download; unpack archives already in data_dir
#                     (miplib2017.zip, miplib2010.zip, miplib2003.tar, miplib3.tar.gz, miplib2.tar.gz, coral.tar)
#   sets           all (default) or one set
#   echo           any fourth argument: only print the commands, change nothing
#
# A set whose archive is missing, or whose folder cannot be entered, is skipped with a message;
# the script never renames or compresses files outside <data_dir>/<set>/.

# Set debug mode (do not do anything; only print)
DEBUG=

# The vpc repo: VPC_DIR if set, otherwise the folder above this script (setup/..)
# (following symlinks to the script, so a link elsewhere still finds the repo)
if [ -z "$VPC_DIR" ]; then
  src="${BASH_SOURCE[0]}"
  while [ -L "$src" ]; do
    d="$(CDPATH= cd -P "$(dirname "$src")" >/dev/null && pwd)"
    src="$(readlink "$src")"
    case "$src" in /*) ;; *) src="$d/$src" ;; esac
  done
  VPC_DIR="$(CDPATH= cd -P "$(dirname "$src")/.." >/dev/null && pwd)"
fi
case "$VPC_DIR" in /*) ;; *) VPC_DIR="$(CDPATH= cd -P "$VPC_DIR" 2>/dev/null >/dev/null && pwd)" ;; esac
if [ -z "$VPC_DIR" ] || [ ! -d "$VPC_DIR" ]; then
  echo "*** VPC_DIR (the root vpc dir) is not a folder. Exiting."
  exit 1
fi

VPC_DATA_DIR="${VPC_DIR}/data/instances/original"
if [ -z "$1" ]; then
  DATA_DIR=${VPC_DATA_DIR}
else
  DATA_DIR="${1}"
fi
# Make DATA_DIR absolute, so nothing below depends on the folder the script is run from
case "$DATA_DIR" in /*) ;; *) DATA_DIR="${PWD}/${DATA_DIR}" ;; esac
while :; do
  case "$DATA_DIR" in */) DATA_DIR="${DATA_DIR%/}" ;; */.) DATA_DIR="${DATA_DIR%/.}" ;; *) break ;; esac
done
if [ -z "$DATA_DIR" ]; then
  echo "*** data_dir cannot be /. Exiting."
  exit 1
fi
echo "DATA_DIR is set to $DATA_DIR"

SKIP_DOWNLOAD=0
if [ "$2" == "1" ]; then
  SKIP_DOWNLOAD=1
fi

SETS="all"
if [ -n "$3" ]; then
  SETS=$3
fi

# Set debug mode (do not do anything; only print)
if [ -n "$4" ]; then
  DEBUG=echo
fi

if [ ${SKIP_DOWNLOAD} == 1 ]; then
  echo "Using archives already in $DATA_DIR (no download)"
else
  echo "Instances will be downloaded to $DATA_DIR"
fi

$DEBUG mkdir -p "${DATA_DIR}" || exit 1

FAILED=""

# have_archive <file>: true if the archive is there (always true in debug mode); otherwise say so
have_archive() {
  if [ -n "$DEBUG" ] || [ -f "$1" ]; then
    return 0
  fi
  echo "*** Skipping ${INSTANCES}: archive $1 not found."
  if [ ${SKIP_DOWNLOAD} == 1 ]; then
    echo "    With skip_download=1, the archive must already be in ${DATA_DIR}."
  fi
  FAILED="${FAILED} ${INSTANCES}"
  return 1
}

# download <url> <file>: download unless skip_download=1; on failure remove the partial file
download() {
  if [ ${SKIP_DOWNLOAD} != 1 ]; then
    if ! $DEBUG wget -O "$2" "$1"; then
      echo "*** Download of ${INSTANCES} from $1 failed."
      rm -f "$2"
    fi
  fi
}

# mps_gzip_files <dir>: inside <dir>, add .mps to each regular file and gzip it.
# Runs in a subshell, so a failed cd stops here and the caller's folder is never touched.
# Files already ending in .gz or .bz2 are left alone.
mps_gzip_files() {
  local dir="$1"
  if [ -n "$DEBUG" ]; then
    echo "(cd ${dir} && for each regular file f: mv f f.mps; gzip f.mps)"
    return 0
  fi
  (
    cd "${dir}" || { echo "*** Cannot enter ${dir}; not renaming anything."; exit 1; }
    for f in *; do
      [ -f "$f" ] || continue
      case "$f" in *.gz|*.bz2) continue ;; esac
      case "$f" in *.mps) g="$f" ;; *) g="$f.mps" ;; esac
      [ "$f" == "$g" ] || mv -f -- "$f" "$g" || exit 1
      gzip -f -- "$g" || exit 1
    done
  ) || FAILED="${FAILED} ${INSTANCES}"
}

# move_up <dest> <src_dir> [find tests...]: move what find lists under <src_dir> into <dest>,
# never replacing a file already in <dest> (that one is kept and the duplicate is reported).
# Uses no mv -n (GNU coreutils warns that -n is non-portable). Run with bash, not sh.
move_up() {
  local dest="$1" src="$2" f t
  shift 2
  if [ -n "$DEBUG" ]; then
    echo "find ${src} $* | move each into ${dest} unless ${dest} already has that name"
    return 0
  fi
  [ -d "$src" ] || return 0
  local kept=0
  while IFS= read -r -d '' f; do
    t="${dest}/${f##*/}"
    if [ -e "$t" ] || [ -L "$t" ]; then
      kept=$((kept + 1))
    else
      mv -- "$f" "$t" || FAILED="${FAILED} ${INSTANCES}"
    fi
  done < <(find "$src" "$@" -print0)
  if [ "$kept" -gt 0 ]; then
    echo "  ${kept} file(s) already in ${dest} were kept, not replaced by the copies in ${src}"
  fi
}

# copy_alias <dir> <name>:<alias> ...: copy <dir>/<name>.mps.gz to <dir>/<alias>.mps.gz unless the
# alias is already there (names the repository's lists and data/ip_obj.csv use)
copy_alias() {
  local dir="$1" p src dst
  shift
  for p in "$@"; do
    src="${dir}/${p%%:*}.mps.gz"
    dst="${dir}/${p##*:}.mps.gz"
    if [ -e "$dst" ] || [ -L "$dst" ]; then
      continue
    elif [ -n "$DEBUG" ]; then
      $DEBUG cp "$src" "$dst"
    elif [ -f "$src" ]; then
      cp -- "$src" "$dst" || FAILED="${FAILED} ${INSTANCES}"
    fi
  done
}

if [ "$SETS" == "all" ] || [ "$SETS" == "miplib2017" ]; then
  INSTANCES=miplib2017
  ARCHIVE="${DATA_DIR}/${INSTANCES}.zip"
  echo ""
  echo "Processing ${INSTANCES}"
  download 'https://miplib.zib.de/downloads/collection.zip' "${ARCHIVE}"
  if have_archive "${ARCHIVE}"; then
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    echo "Unpacking ${INSTANCES}"
    if $DEBUG unzip -q -o "${ARCHIVE}" -d "${DATA_DIR}/${INSTANCES}"; then
      # Older archives nest the files under revised-submissions/*/instances/; current ones are flat
      if [ -d "${DATA_DIR}/${INSTANCES}/revised-submissions" ]; then
        move_up "${DATA_DIR}/${INSTANCES}" "${DATA_DIR}/${INSTANCES}/revised-submissions" -name '*.mps.gz' -type f
        $DEBUG rm -r "${DATA_DIR}/${INSTANCES}/revised-submissions"
      fi
      # data/ip_obj.csv also lists mas74 and mas76 as mas074 and mas076
      copy_alias "${DATA_DIR}/${INSTANCES}" mas74:mas074 mas76:mas076
    else
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "miplib2010" ]; then
  # In MIPLIB 2010, unzipping will create desired directory
  INSTANCES=miplib2010
  TYPE=complete
  ARCHIVE="${DATA_DIR}/${INSTANCES}.zip"
  echo ""
  echo "Processing ${INSTANCES}"
  if [ ${TYPE} == "complete" ]; then
    download 'https://miplib2010.zib.de/download/miplib2010-complete.zip' "${ARCHIVE}"
  else
    download 'https://miplib2010.zib.de/download/miplib2010-1.1.3-benchmark.zip' "${ARCHIVE}"
  fi
  if have_archive "${ARCHIVE}"; then
    echo "Unpacking ${INSTANCES}"
    if $DEBUG unzip -q -o "${ARCHIVE}" '*.mps.gz' -d "${DATA_DIR}/${INSTANCES}"; then
      if [ ${TYPE} == "complete" ]; then
        if [ -n "$DEBUG" ] || [ -d "${DATA_DIR}/${INSTANCES}/${INSTANCES}" ]; then
          move_up "${DATA_DIR}/${INSTANCES}" "${DATA_DIR}/${INSTANCES}/${INSTANCES}" -name '*.mps.gz' -type f
          $DEBUG rm -r "${DATA_DIR}/${INSTANCES}/${INSTANCES}"
        fi
      else
        # Did not test below
        move_up "${DATA_DIR}/${INSTANCES}" "${DATA_DIR}/${INSTANCES}" -mindepth 2 -path '*/instances/*' -name '*.mps.gz' -type f
        $DEBUG rm -r "${DATA_DIR}/${INSTANCES}"/miplib2010-*
      fi
    else
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "miplib2003" ]; then
  INSTANCES=miplib2003
  ARCHIVE="${DATA_DIR}/${INSTANCES}.tar"
  echo ""
  echo "Processing ${INSTANCES}"
  download 'https://miplib2010.zib.de/miplib2003/download/miplib2003.tar' "${ARCHIVE}"
  if have_archive "${ARCHIVE}"; then
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    echo "Unpacking ${INSTANCES}"
    if ! $DEBUG tar -xf "${ARCHIVE}" --directory "${DATA_DIR}/${INSTANCES}"; then
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "miplib3" ]; then
  INSTANCES=miplib3
  ARCHIVE="${DATA_DIR}/${INSTANCES}.tar.gz"
  echo ""
  echo "Processing ${INSTANCES}"
  download 'https://miplib2010.zib.de/miplib3/miplib3.tar.gz' "${ARCHIVE}"
  if have_archive "${ARCHIVE}"; then
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    echo "Unpacking ${INSTANCES}"
    # The archive unpacks into a miplib3 folder, moved up into <data_dir>/miplib3
    if $DEBUG tar -xf "${ARCHIVE}" --directory "${DATA_DIR}/${INSTANCES}"; then
      if [ -n "$DEBUG" ] || [ -d "${DATA_DIR}/${INSTANCES}/${INSTANCES}" ]; then
        $DEBUG find "${DATA_DIR}/${INSTANCES}/${INSTANCES}" -mindepth 1 -maxdepth 1 -exec mv -f {} "${DATA_DIR}/${INSTANCES}/" \;
        $DEBUG rm -r "${DATA_DIR}/${INSTANCES}/${INSTANCES}"
      fi
      $DEBUG rm -f "${DATA_DIR}/${INSTANCES}/miplib.cat" "${DATA_DIR}/${INSTANCES}/mps_format" "${DATA_DIR}/${INSTANCES}/references"
      mps_gzip_files "${DATA_DIR}/${INSTANCES}"
    else
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi

  # Add nocard instances from ${VPC_DATA_DIR}/${INSTANCES}/
  cp ${VPC_DATA_DIR}/${INSTANCES}/stein*_nocard* ${DATA_DIR}/${INSTANCES}/
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "miplib2" ]; then
  INSTANCES=miplib2
  ARCHIVE="${DATA_DIR}/${INSTANCES}.tar.gz"
  echo ""
  echo "Processing ${INSTANCES}"
  download 'https://miplib2010.zib.de/miplib2/miplib.tar.gz' "${ARCHIVE}"
  if have_archive "${ARCHIVE}"; then
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    echo "Unpacking ${INSTANCES}"
    # The archive unpacks into a miplib folder, moved up into miplib2
    if $DEBUG tar -xf "${ARCHIVE}" --directory "${DATA_DIR}/${INSTANCES}"; then
      if [ -n "$DEBUG" ] || [ -d "${DATA_DIR}/${INSTANCES}/miplib" ]; then
        move_up "${DATA_DIR}/${INSTANCES}" "${DATA_DIR}/${INSTANCES}/miplib" -mindepth 1 -maxdepth 1
        $DEBUG rm -r "${DATA_DIR}/${INSTANCES}/miplib"
      fi
      $DEBUG rm -f "${DATA_DIR}/${INSTANCES}/miplib.cat" "${DATA_DIR}/${INSTANCES}/mps_format" "${DATA_DIR}/${INSTANCES}/references"
      mps_gzip_files "${DATA_DIR}/${INSTANCES}"
      # the repository's lists and data/ip_obj.csv name MIPLIB 2's stein9 stein09
      copy_alias "${DATA_DIR}/${INSTANCES}" stein9:stein09
      #cp ${DATA_DIR}/miplib2/stein27_nocard.mps.gz ${DATA_DIR}/miplib3/
      #cp ${DATA_DIR}/miplib2/stein45_nocard.mps.gz ${DATA_DIR}/miplib3/
    else
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi

  # Add nocard instances from ${VPC_DATA_DIR}/${INSTANCES}/
  cp ${VPC_DATA_DIR}/${INSTANCES}/stein*_nocard* ${DATA_DIR}/${INSTANCES}/
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "coral" ]; then
  INSTANCES=coral
  ARCHIVE="${DATA_DIR}/${INSTANCES}.tar"
  echo ""
  echo "Processing ${INSTANCES}"
  download 'https://coral.ise.lehigh.edu/wp-content/uploads/mip-instances/instances/ALL_INSTANCE.tar' "${ARCHIVE}"
  if have_archive "${ARCHIVE}"; then
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    echo "Unpacking ${INSTANCES}"
    if $DEBUG tar -xf "${ARCHIVE}" --directory "${DATA_DIR}/${INSTANCES}"; then
      # mcf2 in the archive is danoint; on a rerun, drop the fresh mcf2 copy
      if [ -n "$DEBUG" ] || [ -f "${DATA_DIR}/${INSTANCES}/mcf2.mps.bz2" ]; then
        $DEBUG mv -f "${DATA_DIR}/${INSTANCES}/mcf2.mps.bz2" "${DATA_DIR}/${INSTANCES}/danoint.mps.bz2"
      fi
    else
      echo "*** Unpacking ${ARCHIVE} failed."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi
fi

if [ "$SETS" == "all" ] || [ "$SETS" == "neos" ]; then
  INSTANCES=neos
  echo ""
  echo "Processing ${INSTANCES}"
  SRC="${VPC_DIR}/data/instances/original/neos"
  if [ -z "$DEBUG" ] && [ ! -d "${SRC}" ]; then
    echo "*** Skipping ${INSTANCES}: ${SRC} not found."
    FAILED="${FAILED} ${INSTANCES}"
  elif [ -d "${SRC}" ] && [ "$(CDPATH= cd -P "${SRC}" 2>/dev/null >/dev/null && pwd)" == "$(CDPATH= cd -P "${DATA_DIR}/${INSTANCES}" 2>/dev/null >/dev/null && pwd)" ]; then
    echo "${INSTANCES} is already in ${DATA_DIR}"
  else
    $DEBUG mkdir -p "${DATA_DIR}/${INSTANCES}"
    COPIED=0
    for f in "${SRC}"/*; do
      [ -f "$f" ] || continue
      COPIED=1
      [ -e "${DATA_DIR}/${INSTANCES}/$(basename "$f")" ] && continue
      $DEBUG cp "$f" "${DATA_DIR}/${INSTANCES}/" || { FAILED="${FAILED} ${INSTANCES}"; break; }
    done
    if [ -z "$DEBUG" ] && [ ${COPIED} == 0 ]; then
      echo "*** No instance files in ${SRC}."
      FAILED="${FAILED} ${INSTANCES}"
    fi
  fi
fi

echo ""
if [ -n "$FAILED" ]; then
  echo "Finished with problems in:${FAILED}"
  echo "Instances are in $DATA_DIR"
  exit 1
fi
echo "Finished: instances are in $DATA_DIR"
