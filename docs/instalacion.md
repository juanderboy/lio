# Instalar LIO en Ubuntu o WSL2

Esta guía cubre el ejecutable independiente de LIO y el acoplamiento con Sander de AmberTools26. Usá una copia de Git que contenga este instalador. Los comandos se ejecutan en Bash desde la raíz de esa copia. Elegí una carpeta nueva por compilación, con ruta absoluta sin espacios y en el sistema de archivos Linux de WSL. El instalador no modifica tu configuración de inicio.

## Herramientas comunes

En [Ubuntu 22.04](https://releases.ubuntu.com/jammy/) con permiso de administración, instalá la cadena GNU, Git, las bibliotecas de álgebra lineal y Python para los controles.

```bash
sudo apt update
sudo apt install build-essential gfortran git python3 libblas-dev liblapack-dev libopenblas-dev tar
```

GCC, G++ y GFortran deben pertenecer a la misma familia. OpenBLAS aporta además las rutinas de control de hilos que usa el SCF. El caso básico usa los funcionales internos. Libxc externo, Libint, MPI y MAGMA son opciones separadas que esta receta no activa. Con una instalación administrada podés usar módulos equivalentes en lugar de apt.

Para usar solo CPU basta con estos pasos.

```bash
./install.sh --check --cpu
./install.sh --cpu --prefix "$HOME/lio_cpu"
source "$HOME/lio_cpu/activate.sh"
```

## GPU NVIDIA

1. En Windows instalá el [driver NVIDIA](https://www.nvidia.com/Download/index.aspx) en el anfitrión y comprobá [WSL2](https://learn.microsoft.com/windows/wsl/install). En Linux nativo instalá el driver para tu distribución. Ejecutá `nvidia-smi` dentro de la terminal donde vas a compilar.
2. Descargá el [CUDA Toolkit 13.0](https://developer.nvidia.com/cuda-13-0-0-download-archive) para Linux x86_64 y seleccioná WSL-Ubuntu o la distribución nativa. Seguí los pasos del repositorio de NVIDIA. En WSL instalá únicamente `cuda-toolkit-13-0`. Evitá los metapaquetes que instalan un controlador Linux, según la [guía de NVIDIA](https://docs.nvidia.com/cuda/wsl-user-guide/index.html). Se necesitan nvcc, headers, runtime, cuBLAS y cuSOLVER. La versión mostrada por nvidia-smi describe el driver. Comprobá el compilador por separado.
3. Si hay varios toolkits fijá CUDA_HOME. El instalador usa la capacidad de cómputo de la primera placa que informa nvidia-smi y verifica que nvcc pueda generar su código. En equipos heterogéneos verificá la arquitectura impresa antes de compilar.

```bash
export CUDA_HOME=/usr/local/cuda-13.0
"$CUDA_HOME/bin/nvcc" --version
./install.sh --check --gpu
./install.sh --gpu --prefix "$HOME/lio_gpu"
source "$HOME/lio_gpu/activate.sh"
command -v liosolo
```

El instalador usa cuatro procesos de compilación. Para reducir el uso de RAM anteponé `JOBS=2` al comando. La copia incluye los archivos versionados con sus modificaciones locales. Revisá `git status` antes de empezar. Los archivos nuevos sin seguimiento quedan fuera. Cada directorio conserva la revisión, el diff local y make.log. Para reintentar usá otra carpeta.

## Agregar Sander de AmberTools26

Instalá también las herramientas de configuración, generación de analizadores, compresión y bibliotecas numéricas. Esta lista proporciona un entorno de partida para Ubuntu. Algunas dependencias tienen copias internas en AmberTools.

```bash
sudo apt install cmake bison flex m4 bzip2 zlib1g-dev libbz2-dev libreadline-dev libarpack2-dev libfftw3-dev
```

Como alternativa, en Ubuntu 22.04 amd64 con la cadena GNU, zlib y OpenBLAS ya presentes, podés descargar las herramientas adicionales en una carpeta privada. Requiere índices de apt vigentes y acceso a los repositorios de Ubuntu. Conservá el directorio y activalo antes de compilar y de usar Sander. El script extrae paquetes sin instalarlos en el sistema. No resuelve recursivamente dependencias ausentes en una distribución mínima.

```bash
./tools/amber_deps_ubuntu.sh "$HOME/amber_deps"
source "$HOME/amber_deps/env.sh"
```

Descargá **el código fuente de AmberTools26** en [Get Amber](https://ambermd.org/GetAmber.php) con tu nombre e institución. Conservá el archivo original. El instalador verifica el MD5 publicado para la distribución inicial y rechaza otras revisiones. Para una revisión nueva hay que cotejar el valor publicado antes de actualizarlo. No se requiere PMEMD. Un Sander precompilado de Conda puede carecer de la interfaz de LIO.

```bash
src="$HOME/Downloads/ambertools26.tar.bz2"
./install.sh --check --gpu --amber "$src"
./install.sh --gpu --amber "$src" --prefix "$HOME/lio_amber26"
source "$HOME/lio_amber26/activate.sh"
command -v sander
ldd "$(command -v sander)" | grep -E 'g2g|cuda|not found'
```

Esta opción compila LIO y el objetivo sander. Conservá todo el árbol de compilación porque el ejecutable usa bibliotecas relativas a él. CMake recibe LIOHOME y FORCE_EXTERNAL_LIBS=lio. La opción CUDA=FALSE corresponde a AmberTools. LIO se encarga del cálculo electrónico GPU. Verificá que libg2g.so y liblio-g2g.so pertenezcan a la copia nueva. Si instalaste dependencias en rutas privadas activalas también en cada sesión.

## Qué comprueba la instalación

El ensayo de agua verifica convergencia, energía, Fukui, Mulliken, fuerzas y dipolo. En GPU se exige además el mensaje del dispositivo. En Ubuntu 22.04 con WSL2, GCC 11.4, RTX 5070 y CUDA 13.0 se obtuvieron 13 iteraciones y energías totales de −76.066854 y −76.066859 Ha en CPU y GPU. Ambas pasaron los cinco controles de referencia. El diagnóstico previo no sustituye la compilación ni la prueba.

Para validar QM/MM hay que ejecutar Sander con una topología y un reinicio conocidos, verificar términos QM–MM, convergencia y continuidad de las velocidades y el reloj. El control de enlace por sí solo no acredita esa prueba.

## Equipos con CUDA anterior

En CeCAR se compiló con GCC 10.3 y [CUDA 11.8](https://developer.nvidia.com/cuda-11-8-0-download-archive) para sm_75 y sm_89. CUDA 11.1 carecía de las API de asignación asíncrona empleadas por esta rama. En CUDA 11.8 la llamada a cudaGraphInstantiate debe devolver su estado para evaluar el fallo. La macro CUDA_CHECK devuelve void. Evitá copiar una biblioteca de runtime antigua dentro de otro toolkit. Si ldd muestra dependencias ausentes, revisá el entorno de compilación y de ejecución antes de correr.

## Verificación de Sander en WSL2

Con CMake 3.22.1 y las herramientas privadas de Ubuntu 22.04, Sander de AmberTools26 completó dos tramos consecutivos de diez pasos en RTX 5070. El enlazador advirtió que el símbolo debug_ tenía tamaños diferentes en Sander y la biblioteca ARPACK externa. La compilación terminó y el ensayo corto funcionó. Si aparece esa advertencia, conservá el log y revisá la elección de ARPACK antes de producción. El ensayo no valida todos los usos de esa biblioteca ni la estabilidad en trayectorias largas.
