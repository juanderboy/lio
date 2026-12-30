# Gradiente analítico de la cuadratura PBE

El cálculo experimental se activa en tiempo de ejecución con `LIO_PBE_GRAD=1`. Se conserva el comportamiento anterior al omitir la variable o darle otro valor. La opción actúa en el cálculo de fuerzas para PBE interno puro, tanto restringido como unrestricted, en CPU y CUDA. Quedan fuera PBE0, Libxc y otros funcionales. Las pruebas locales cubren la grilla 3/3 en doble y mixta. Falta validar las trayectorias QM/MM con Sander.

Después de compilar LIO y activar su entorno, se pueden comparar ambos caminos en directorios independientes con los mismos archivos de entrada.

```bash
LIO_PBE_GRAD=1 "$LIOHOME/liosolo/liosolo" -i lio.in -c geom.xyz -v
```

Para verificar el ejecutable, desde la raíz del repositorio se puede correr `python3 test/test_pbe_gradient.py`. La prueba compara el gradiente de agua restringida, agua unrestricted y O₂ triplete contra diferencias centrales de energías SCF. El umbral absoluto de 1e-5 Hartree/bohr contempla la precisión mixta y el redondeo de la salida. El test requiere Python 3, las bases de LIO y el entorno del ejecutable activo.

## Qué se deriva

La energía de cada punto es su peso por la densidad de energía XC. Con matrices de densidad y listas activas fijas se derivan las funciones de base, las coordenadas del punto que acompaña a su núcleo y la partición de Becke normalizada. Las derivadas del funcional respecto de las densidades y de sus gradientes se comparten entre CPU y GPU. Para capa abierta la correlación depende del gradiente de la densidad total, por lo que se incluyen los términos cruzados de espín.

La opción conserva el SCF y la construcción de la matriz de Fock. La comprobación de la derivada XC a densidad fija y la comparación del gradiente total con energías de SCF independientes son controles diferentes. Un cambio de solución electrónica o de lista activa puede afectar al segundo. También puede persistir sensibilidad a rotaciones.

## Costo y límites

En CUDA se reutiliza memoria por dispositivo para las dos contracciones de cada canal y la respuesta de los pesos. El espacio temporal crece con el producto entre puntos y funciones locales y con el cuadrado del número de centros locales. En mixta las matrices de trabajo siguen la precisión de las funciones de base. La evaluación de las derivadas parciales y la acumulación final usan doble precisión. El costo depende de la composición y de la distribución de puntos. Conviene medir sobre el sistema de interés antes de usarlo en producción.
