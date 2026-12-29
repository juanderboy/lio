#!/usr/bin/env bash
# Build a private copy from the tracked working tree, including local edits.
set -eo pipefail
cd "$(dirname "$0")"
mode=gpu
check=0
prefix=
amber=
jobs=${JOBS:-4}
usage() {
  echo 'Usage: ./install.sh [--check] [--gpu|--cpu] [--prefix NEW_DIR] [--amber /path/to/ambertools26.tar.bz2]'
}
while (($#)); do
  case $1 in
    --check) check=1 ;;
    --gpu) mode=gpu ;;
    --cpu) mode=cpu ;;
    --amber) amber=${2:?Missing AmberTools26 archive}; shift ;;
    --prefix) prefix=${2:?Missing prefix}; shift ;;
    --help|-h) usage; exit ;;
    *) usage >&2; exit 2 ;;
  esac
  shift
done
[[ $jobs =~ ^[1-9][0-9]*$ ]] || exit 2
bad=0
printf 'LIO · Comprobación de dependencias para %s%s\n' "${mode^^}" "${amber:+ + Sander}"
missing() { printf '[ERROR] Falta o es incompatible %s\n' "$*" >&2; bad=$((bad+1)); }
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
  echo 'No se pudieron comprobar BLAS, LAPACK y OpenBLAS sin gcc.'
fi
opts=(cpu=1 cuda=0)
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
    printf '[OK] GPU NVIDIA (sm_%s)\n' "$sm"
  else
    missing 'nvidia-smi o el acceso a la GPU'
    if [[ -d /usr/lib/wsl/lib ]] || grep -qi microsoft /proc/version; then
      echo 'En WSL2 comprobá nvidia-smi en Windows y actualizá allí el controlador NVIDIA. No instales el driver Linux dentro de WSL. https://docs.nvidia.com/cuda/wsl-user-guide/' >&2
    else
      echo 'Probá nvidia-smi en un nodo con GPU asignada. En Linux local revisá el controlador en https://www.nvidia.com/Download/index.aspx' >&2
    fi
  fi
  if [[ -x $CUDA_HOME/bin/nvcc ]]; then
    nvcc --version | sed -n 's/^Cuda compilation tools, release /[OK] CUDA /p' || cuda_error 'la ejecución de nvcc'
    if [[ -n $sm ]]; then
      nvcc --list-gpu-code | grep -Fx "sm_$sm" >/dev/null || cuda_error "el soporte de nvcc para sm_$sm"
    fi
  else
    cuda_error 'nvcc en CUDA_HOME'
  fi
  opts=(cpu=0 cuda=1 "GENCODE_FLAGS=-gencode arch=compute_$sm,code=sm_$sm -gencode arch=compute_$sm,code=compute_$sm")
fi
if [[ -n $amber ]]; then
  for tool in cmake bison flex m4 bzip2; do tool_check "$tool"; done
  if [[ ! -f $amber || ! -r $amber ]]; then
    missing "el archivo de AmberTools26 ($amber)"
    echo 'Indicá con --amber la ruta al .tar.bz2 original. Descargá el código fuente de AmberTools26 en https://ambermd.org/GetAmber.php' >&2
  elif ! echo "370620f5ddb646e552a182ce8625b78e  $(realpath -- "$amber")" | md5sum -c --status; then
    missing 'la suma MD5 de AmberTools26'
    echo 'Comprobá la versión en https://ambermd.org/GetAmber.php y volvé a descargar el archivo si está dañado. Esta receta usa la distribución inicial.' >&2
  else
    amber=$(realpath -- "$amber")
    echo '[OK] Archivo de AmberTools26 verificado'
  fi
fi
disk=${prefix:-$PWD}
while [[ ! -d $disk ]]; do disk=$(dirname "$disk"); done
df -h --output=avail,pcent "$disk" | awk 'NR==2 {print "Espacio libre en el volumen consultado: " $1 " (" $2 " usado)"}'
if ((bad)); then
  if ((${#packages[@]})); then
    printf '\nEn Ubuntu o Debian podés instalar los paquetes faltantes con\n  sudo apt update && sudo apt install %s\n' "${packages[*]}" >&2
  fi
  if ((need_cuda)); then
    found=0
    for candidate in /usr/local/cuda /usr/local/cuda-*; do
      [[ -x $candidate/bin/nvcc && -f $candidate/include/cuda_runtime.h ]] || continue
      [[ -f $candidate/lib64/libcudart.so && -f $candidate/lib64/libcublas.so && -f $candidate/lib64/libcusolver.so ]] || continue
      if [[ -n $sm ]] && ! "$candidate/bin/nvcc" --list-gpu-code 2>/dev/null | grep -Fx "sm_$sm" >/dev/null; then continue; fi
      printf 'Encontré otro CUDA Toolkit. Probá en esta terminal\n  export CUDA_HOME=%q\n  export PATH="$CUDA_HOME/bin:$PATH"\n' "$candidate" >&2
      found=1
      break
    done
    if (( ! found )); then
      echo 'Si ya tenés CUDA, apuntá CUDA_HOME al directorio que contiene bin/nvcc. Para instalar un toolkit compatible con tu GPU, elegí tu sistema en https://developer.nvidia.com/cuda-toolkit-archive y seguí las instrucciones de NVIDIA. En WSL elegí WSL-Ubuntu y solo el toolkit.' >&2
    fi
  fi
  printf 'Resultado: %d problema(s). Revisá las líneas [ERROR] y docs/instalacion.md.\n' "$bad" >&2
  exit 1
fi
echo 'Resultado: todas las dependencias comprobadas están disponibles.'
if ((check)); then echo 'Solo diagnóstico. No se compiló ni instaló nada.'; fi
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
  python3 check_test.py
)
if [[ -n $amber ]]; then
  cd "$prefix"
  tar xjf "$amber"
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
