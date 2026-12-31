# Installing LIO on Ubuntu or WSL2

This guide covers standalone LIO and its interface to Sander from AmberTools26. Run the commands in Bash from the root of a Git checkout that includes the installer. Choose a new absolute path without spaces for each build. On WSL2, use the Linux filesystem. The installer leaves your shell startup files unchanged.

## Common dependencies

On [Ubuntu 22.04](https://releases.ubuntu.com/jammy/), install the GNU toolchain, Git, linear algebra libraries and Python with administrator privileges.

```bash
sudo apt update
sudo apt install build-essential gfortran git python3 libblas-dev liblapack-dev libopenblas-dev tar
```

Use compatible versions of GCC, G++ and GFortran. OpenBLAS supplies the thread control routines used by the SCF solver. This build uses LIO's internal functionals. It leaves external Libxc, Libint, MPI and MAGMA disabled. On managed systems, equivalent environment modules can supply these dependencies.

## CPU installation

```bash
./install.sh --check --cpu
./install.sh --cpu --prefix "$HOME/lio_cpu"
source "$HOME/lio_cpu/activate.sh"
```

## NVIDIA GPU installation

1. On Windows, install the [NVIDIA driver](https://www.nvidia.com/Download/index.aspx) on the host and check your [WSL2 setup](https://learn.microsoft.com/windows/wsl/install). On native Linux, install the driver for your distribution. Run `nvidia-smi` in the shell where you plan to build LIO.
2. Download [CUDA Toolkit 13.0](https://developer.nvidia.com/cuda-13-0-0-download-archive) for Linux x86_64 and select WSL-Ubuntu or your native distribution. Follow NVIDIA's repository instructions. On WSL, install only `cuda-toolkit-13-0`. Avoid packages that install a Linux driver, as explained in the [NVIDIA WSL guide](https://docs.nvidia.com/cuda/wsl-user-guide/index.html). LIO needs nvcc, CUDA headers, the runtime, cuBLAS and cuSOLVER. The CUDA version in `nvidia-smi` indicates driver support. Check the compiler version separately.
3. Set `CUDA_HOME` if you have multiple toolkits. The installer detects the compute capability of the first GPU listed by `nvidia-smi` and checks whether nvcc supports it. On a machine with different GPU models, verify the reported architecture before building.

```bash
export CUDA_HOME=/usr/local/cuda-13.0
"$CUDA_HOME/bin/nvcc" --version
./install.sh --check --gpu
./install.sh --gpu --prefix "$HOME/lio_gpu"
source "$HOME/lio_gpu/activate.sh"
command -v liosolo
```

The default build uses four parallel jobs. Prefix the installer command with `JOBS=2` to reduce memory use. Review `git status` first. The installer copies tracked files including local edits and skips untracked files. Each build directory records the revision, local diff and `make.log`. Choose a new directory for each retry.

## Adding Sander from AmberTools26

Install the additional build tools, parser generators, compression libraries and numerical dependencies. AmberTools bundles some of these dependencies.

```bash
sudo apt install cmake bison flex m4 bzip2 zlib1g-dev libbz2-dev libreadline-dev libarpack2-dev libfftw3-dev
```

On Ubuntu 22.04 amd64 with GNU tools, zlib and OpenBLAS already available, you can also download the extra tools into a private directory. This requires current apt indexes and access to Ubuntu repositories. The helper extracts packages locally without installing them system-wide. On minimal systems, you may need to install additional dependencies manually. Keep the directory and activate it before building and running Sander.

```bash
./tools/amber_deps_ubuntu.sh "$HOME/amber_deps"
source "$HOME/amber_deps/env.sh"
```

Download the **AmberTools26 source archive** from [Get Amber](https://ambermd.org/GetAmber.php) using your name and institution. Keep the original archive. The installer checks the published MD5 checksum for the initial release and rejects other revisions. Verify the published checksum before updating it for a newer release. PMEMD is optional. A prebuilt Conda installation of Sander may lack the LIO interface.

```bash
src="$HOME/Downloads/ambertools26.tar.bz2"
./install.sh --check --gpu --amber "$src"
./install.sh --gpu --amber "$src" --prefix "$HOME/lio_amber26"
source "$HOME/lio_amber26/activate.sh"
command -v sander
ldd "$(command -v sander)" | grep -E 'g2g|cuda|not found'
```

This option builds LIO and the Sander target. Keep the entire build tree because Sander loads libraries relative to it. CMake receives `LIOHOME` and `FORCE_EXTERNAL_LIBS=lio`. The `CUDA=FALSE` setting applies to AmberTools. LIO performs electronic structure calculations on the GPU. Verify that `libg2g.so` and `liblio-g2g.so` resolve to the new installation. Activate any private dependencies in each session.

## CPU threads for GPU runs

The GPU activation script defaults to up to four OpenMP and OpenBLAS threads. It respects existing settings. For unset values it uses the available CPU count, the Slurm allocation per task (one if unspecified in a job), the OpenMP thread limit and the first OpenMP team size. Explicit values take precedence. Set them before starting Sander or LIOsolo. To compare a single BLAS thread with the default, run the same input with `OPENBLAS_NUM_THREADS=1` prefixed to the command. Activation affects other programs in that shell as well.

## Installation checks

The water test checks convergence, energy, Fukui indices, Mulliken populations, forces and dipole. GPU builds also require a device identification message. On Ubuntu 22.04 under WSL2 with GCC 11.4, an RTX 5070 and CUDA 13.0, both calculations converged in 13 iterations. The CPU and GPU energies were −76.066854 and −76.066859 Ha, respectively. Both passed all five reference checks. After the dependency check, build and run the test to verify the installation.

To validate QM/MM, run Sander with a known topology and restart. Check QM–MM terms, SCF convergence and continuity of velocities and simulation time across restarts. Library resolution alone cannot establish these properties.

## Older CUDA toolkits

The CeCAR build used GCC 10.3 and [CUDA 11.8](https://developer.nvidia.com/cuda-11-8-0-download-archive) for sm_75 and sm_89. CUDA 11.1 lacked the asynchronous allocation APIs used by this branch. With CUDA 11.8, retain the return status of `cudaGraphInstantiate` when handling errors. The `CUDA_CHECK` macro returns void. Avoid copying an older runtime library into another toolkit. If `ldd` reports missing dependencies, check both build and runtime environments before running LIO.

## Sander verification on WSL2

With CMake 3.22.1 and private Ubuntu 22.04 tools, Sander from AmberTools26 completed two consecutive ten-step segments on an RTX 5070. The linker reported different sizes for the `debug_` symbol in Sander and the external ARPACK library. The build and short run succeeded. If you see this warning, keep the log and review the ARPACK library selection before production. This test covers neither all ARPACK usage nor long trajectory stability.
