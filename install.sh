#!/usr/bin/env bash
# Build a private copy from the tracked working tree, including local edits.
set -eo pipefail
cd "$(dirname "$0")"
mode=gpu
spherical=0
check=0
prefix=
amber=
jobs=${JOBS:-4}
usage() {
  echo 'Usage: ./install.sh [--check] [--gpu|--cpu] [--spherical] [--prefix NEW_DIR] [--amber /path/to/ambertools26.tar.bz2]'
}
while (($#)); do
  case $1 in
    --check) check=1 ;;
    --gpu) mode=gpu ;;
    --cpu) mode=cpu ;;
    --spherical) spherical=1 ;;
    --amber) amber=${2:?Missing AmberTools26 archive}; shift ;;
    --prefix) prefix=${2:?Missing prefix}; shift ;;
    --help|-h) usage; exit ;;
    *) usage >&2; exit 2 ;;
  esac
  shift
done
[[ $jobs =~ ^[1-9][0-9]*$ ]] || exit 2
if (( spherical )) && [[ $mode != cpu ]]; then
  echo 'Use --cpu with --spherical. The spherical kernels require CPU double precision.' >&2
  exit 2
fi
bad=0
printf 'LIO · Dependency check for %s%s\n' "${mode^^}" "${amber:+ + Sander}"
missing() { printf '[ERROR] Missing or incompatible dependency: %s\n' "$*" >&2; bad=$((bad+1)); }
packages=()
package_error() {
  missing "$1"
  local pkg=${2:-$1}
  case $pkg in
    gcc|g++|make) pkg=build-essential ;;
    ldd) pkg=libc-bin ;;
  esac
  if [[ " ${packages[*]} " != *" $pkg "* ]]; then packages+=("$pkg"); fi
}
cuda_error() { missing "$1"; need_cuda=1; }
need_cuda=0
tool_check() {
  if command -v "$1" >/dev/null; then
    printf '[OK] %s\n' "$("$1" --version 2>&1 | sed -n '1p')"
  else
    package_error "$1"
  fi
}
for tool in git tar make gcc g++ gfortran python3 ldd; do
  tool_check "$tool"
done
if command -v gcc >/dev/null; then
  for lib in blas lapack openblas; do
    path=$(gcc -print-file-name="lib$lib.so") || path=
    if [[ -f $path ]]; then printf '[OK] %s\n' "${lib^^}"; else package_error "lib$lib.so" "lib$lib-dev"; fi
  done
else
  echo 'Cannot check BLAS, LAPACK and OpenBLAS without gcc.'
fi
opts=(cpu=1 cuda=0)
if (( spherical )); then opts+=(precision=1 spherical=1); fi
if [[ $mode == gpu ]]; then
  if [[ -z $CUDA_HOME ]]; then
    if command -v nvcc >/dev/null; then CUDA_HOME=$(dirname "$(dirname "$(realpath "$(command -v nvcc)")")")
    else CUDA_HOME=/usr/local/cuda; fi
  fi
  export CUDA_HOME PATH="$CUDA_HOME/bin:$PATH"
  export LD_LIBRARY_PATH="$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"
  if [[ -d /usr/lib/wsl/lib ]]; then
    export LIBRARY_PATH="/usr/lib/wsl/lib:${LIBRARY_PATH:-}"
    export LD_LIBRARY_PATH="/usr/lib/wsl/lib:$LD_LIBRARY_PATH"
  fi
  for lib in cudart cublas cusolver; do
    [[ -f $CUDA_HOME/lib64/lib$lib.so ]] || cuda_error "$CUDA_HOME/lib64/lib$lib.so"
  done
  [[ -f $CUDA_HOME/include/cuda_runtime.h ]] || cuda_error cuda_runtime.h
  sm=
  if cap=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | sed -n '1p') && [[ $cap =~ ^[0-9]+[.][0-9]$ ]]; then
    sm=${cap/./}
    printf '[OK] NVIDIA GPU (sm_%s)\n' "$sm"
  else
    missing 'nvidia-smi or GPU access'
    if [[ -d /usr/lib/wsl/lib ]] || grep -qi microsoft /proc/version; then
      echo 'On WSL2, check nvidia-smi and update the NVIDIA driver on Windows. Do not install the Linux driver inside WSL. https://docs.nvidia.com/cuda/wsl-user-guide/' >&2
    else
      echo 'Run nvidia-smi on a node with an allocated GPU. On native Linux, check the driver at https://www.nvidia.com/Download/index.aspx' >&2
    fi
  fi
  if [[ -x $CUDA_HOME/bin/nvcc ]]; then
    nvcc --version | sed -n 's/^Cuda compilation tools, release /[OK] CUDA /p' || cuda_error 'nvcc execution'
    if [[ -n $sm ]]; then
      nvcc --list-gpu-code | grep -Fx "sm_$sm" >/dev/null || cuda_error "nvcc support for sm_$sm"
    fi
  else
    cuda_error 'nvcc under CUDA_HOME'
  fi
  opts=(cpu=0 cuda=1 "GENCODE_FLAGS=-gencode arch=compute_$sm,code=sm_$sm -gencode arch=compute_$sm,code=compute_$sm")
fi
if [[ -n $amber ]]; then
  for tool in cmake bison flex m4 bzip2; do tool_check "$tool"; done
  if [[ ! -f $amber || ! -r $amber ]]; then
    missing "AmberTools26 archive ($amber)"
    echo 'Pass the original .tar.bz2 path with --amber. Download the AmberTools26 source archive from https://ambermd.org/GetAmber.php' >&2
  elif ! echo "370620f5ddb646e552a182ce8625b78e  $(realpath -- "$amber")" | md5sum -c --status; then
    missing 'AmberTools26 MD5 checksum'
    echo 'Check the version at https://ambermd.org/GetAmber.php and download the archive again if damaged. This installer expects the initial release.' >&2
  else
    amber=$(realpath -- "$amber")
    echo '[OK] AmberTools26 archive verified'
  fi
fi
disk=${prefix:-$PWD}
while [[ ! -d $disk ]]; do disk=$(dirname "$disk"); done
df -h --output=avail,pcent "$disk" | awk 'NR==2 {print "Available disk space: " $1 " (" $2 " used)"}'
if ((bad)); then
  if ((${#packages[@]})); then
    printf '\nOn Ubuntu or Debian, run the following command to install missing packages.\n  sudo apt update && sudo apt install %s\n' "${packages[*]}" >&2
  fi
  if ((need_cuda)); then
    found=0
    for candidate in /usr/local/cuda /usr/local/cuda-*; do
      [[ -x $candidate/bin/nvcc && -f $candidate/include/cuda_runtime.h ]] || continue
      [[ -f $candidate/lib64/libcudart.so && -f $candidate/lib64/libcublas.so && -f $candidate/lib64/libcusolver.so ]] || continue
      if [[ -n $sm ]] && ! "$candidate/bin/nvcc" --list-gpu-code 2>/dev/null | grep -Fx "sm_$sm" >/dev/null; then continue; fi
      printf 'Found another CUDA toolkit. Try the following in this shell.\n  export CUDA_HOME=%q\n  export PATH="$CUDA_HOME/bin:$PATH"\n' "$candidate" >&2
      found=1
      break
    done
    if (( ! found )); then
      echo 'If CUDA is installed, set CUDA_HOME to the directory containing bin/nvcc. To install a compatible toolkit, select your system at https://developer.nvidia.com/cuda-toolkit-archive and follow NVIDIA instructions. On WSL select WSL-Ubuntu and install only the toolkit.' >&2
    fi
  fi
  printf 'Found %d issue(s). Check the [ERROR] lines and docs/instalacion.md.\n' "$bad" >&2
  exit 1
fi
echo 'All checked dependencies are available.'
if ((check)); then echo 'Check only. Nothing was built or installed.'; fi
((check==0)) || exit 0
[[ $prefix == /* && $prefix != *[[:space:]]* && ! -e $prefix ]] || { echo 'Choose a new absolute --prefix without spaces' >&2; exit 2; }
mkdir "$prefix"
export LIOHOME="$prefix/lio"
mkdir "$LIOHOME"
git ls-files -z | tar --null -T - -cf - | tar -xf - -C "$LIOHOME"
git rev-parse HEAD > "$prefix/revision"
git diff HEAD > "$prefix/local.patch"
cd "$LIOHOME"
make -j"$jobs" liosolo "${opts[@]}" > "$prefix/make.log" 2>&1 || { tail -20 "$prefix/make.log"; exit 1; }
{
  if [[ $mode == gpu ]]; then
    printf 'export CUDA_HOME=%q\n' "$CUDA_HOME"
    echo 'export LD_LIBRARY_PATH="$CUDA_HOME/lib64:${LD_LIBRARY_PATH:-}"'
    cat <<'LIO_GPU_THREADS'
# GPU runs use up to four CPU threads by default. Keep explicit settings.
_lio_threads=$(env -u OMP_NUM_THREADS -u OMP_THREAD_LIMIT nproc 2>/dev/null || echo 1)
(( _lio_threads <= 4 )) || _lio_threads=4
for _lio_limit in "${SLURM_CPUS_PER_TASK:-${SLURM_JOB_ID:+1}}" "${OMP_THREAD_LIMIT:-}" "${OMP_NUM_THREADS:-}"; do
    _lio_limit=${_lio_limit%%,*}
    if [[ $_lio_limit =~ ^[1-9][0-9]*$ ]] && (( _lio_limit < _lio_threads )); then
        _lio_threads=$_lio_limit
    fi
done
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-$_lio_threads}"
export OPENBLAS_NUM_THREADS="${OPENBLAS_NUM_THREADS:-$_lio_threads}"
unset _lio_limit _lio_threads
LIO_GPU_THREADS
  fi
  printf 'source %q\n' "$LIOHOME/liohome.sh"
} > "$prefix/activate.sh"
source "$prefix/activate.sh"
(
  cd test/LIO_test/00_agua
  unset LIOBIN
  OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 bash run.sh
  grep 'Convergence achieved' output
  if [[ $mode == gpu ]]; then grep 'GPU Device used' output; fi
  if (( spherical )); then python3 check_test.py --cpu-double
  else python3 check_test.py
  fi
)
if [[ -n $amber ]]; then
  cd "$prefix"
  tar xjf "$amber"
  # Sander reads the namelist itself and passes both values to LIO.
  interface=ambertools26_src/AmberTools/src/sander/qm2_extern_lio_module.F90
  sed -i -E 's/^([[:space:]]+IGRID2? = )2[[:space:]]*$/\13/' "$interface"
  grep -Eq '^[[:space:]]+IGRID = 3$' "$interface"
  grep -Eq '^[[:space:]]+IGRID2 = 3$' "$interface"
  cmake -S ambertools26_src -B build -DCOMPILER=GNU -DCMAKE_INSTALL_PREFIX="$prefix/ambertools26" \
    -DMPI=FALSE -DCUDA=FALSE -DBUILD_PYTHON=FALSE -DINSTALL_TESTS=FALSE -DDOWNLOAD_MINICONDA=FALSE \
    -DCHECK_UPDATES=FALSE -DLIOHOME="$LIOHOME" -DFORCE_EXTERNAL_LIBS=lio -DCMAKE_BUILD_RPATH_USE_ORIGIN=ON
  cmake --build build --target sander -j"$jobs"
  bin="$prefix/build/AmberTools/src/sander"
  ldd "$bin/sander" > libs.txt
  grep -F "$LIOHOME/lioamber/liblio-g2g.so" libs.txt
  grep -F "$LIOHOME/g2g/libg2g.so" libs.txt
  if grep 'not found' libs.txt; then exit 1; fi
  # Keep private ARPACK visible after the build shell exits.
  arpack=$(awk '/libarpack[.]so.* => \// {print $3; exit}' libs.txt)
  if [[ -n $arpack ]]; then
    printf 'export LD_LIBRARY_PATH=%q:"${LD_LIBRARY_PATH:-}"\n' "$(dirname "$arpack")" >> activate.sh
  fi
  printf 'export AMBERHOME=%q\nexport PATH=%q:$PATH\n' "$prefix/ambertools26_src" "$bin" >> activate.sh
fi
echo "source $prefix/activate.sh"
