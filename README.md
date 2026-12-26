# TFG_COCG

Método **Conjugate Orthogonal Conjugate Gradient** (COCG) para sistemas lineales con matriz compleja simétrica no hermitiana.

| Ruta | Contenido |
|---|---|
| `TFG_AntónSotoMartínez_Final.pdf` | TFG original (USC, 2025) |
| `cocg.m`, `prinCOCG.m`, `rnd_csPD.m`, `mmread.m` | Código MATLAB. `cocg.m` y `prinCOCG.m` están corregidos respecto al TFG; la versión original está en el historial de git. Probados en GNU Octave 11.3, no en MATLAB |
| `python/csym.py` | COCG (con precondicionador y suavizado QMR) y COCR |
| `python/test_csym.py`, `python/run_experiments.py` | Tests y generación de todas las tablas y figuras |
| `note/cocg_note.pdf` | Nota técnica en inglés |
| `python/shifted.py`, `python/options.py` | COCG desplazado y su aplicación a opciones multiactivo (Black–Scholes por integral de contorno) |
| `python/timestepping.py` | Métodos con los que se compara: Crank–Nicolson, ADI (Craig–Sneyd modificado) y Lanczos |
| `python/test_shifted.py`, `python/test_options.py`, `python/run_options.py` | Tests y experimentos de esa ampliación |

```
pip install numpy scipy matplotlib pytest
cd python
python -m pytest
python run_experiments.py      # unos 3 minutos
python run_options.py          # entre 1 y 4 minutos; admite secciones: python run_options.py greeks
cd ../note && pdflatex cocg_note && pdflatex cocg_note
```

**Aviso.** Los ficheros `young*.mtx` declaran `symmetric`, pero sus datos no son simétricos; véase la sección 5 de la nota.

## Ampliación: opciones multiactivo

Texto completo, en inglés: [note/options_case_study.pdf](note/options_case_study.pdf) (7 páginas).

En log-precios y tras un cambio de variable, Black–Scholes con activos correlacionados es `w' = -Hw` con `H` real simétrica definida positiva. La integral de contorno lleva a sistemas `(z_j I + H) x_j = b`, complejos simétricos y con `b` real, en los que COCG no sufre *breakdown* (Proposición 3.2 de la nota). Un único espacio de Krylov sirve para todos los nodos y vencimientos, con una cota calculable del error.

Opción sobre una cesta de tres activos con barrera, 59 319 incógnitas, tolerancia 1e-6:

| Método | Productos con `H` |
|---|---|
| COCG desplazado | 112 |
| COCG nodo a nodo | 691 |
| `scipy.sparse.linalg.expm_multiply` (precisión de máquina) | 2062 |

![Error y cota](note/generated/options.png)

### Comparación en tiempo

![Coste frente a precisión](note/generated/options_methods.png)

- **Lanczos guardando la base es entre 1,4 y 2,7 veces más rápido** que COCG desplazado a igual precisión: comparten espacio de Krylov y el segundo actualiza un par de vectores complejos por nodo. A cambio, COCG desplazado ocupa menos memoria (unos 36 vectores reales frente a 110 en el caso más preciso) y da una cota del error.
- Con error relativo en torno a 1e-3, suficiente para esta malla, ADI cuesta lo mismo que COCG desplazado. Por debajo de 1e-4 ganan con claridad los métodos de Krylov.
- Un solo hilo, una sola máquina, mejor de dos medidas de tiempo de CPU.

### Sensibilidades

`price_and_greeks` devuelve el precio, delta, gamma, theta y las derivadas respecto al tipo de interés, las volatilidades y las correlaciones. Como `(z_j I + H)` es simétrica, el problema adjunto tiene la misma matriz, y **una segunda ejecución basta para todos los parámetros**. En el ejemplo anterior salen 14 sensibilidades por 2 veces el coste del precio. Comprobado con diferencias finitas del precio completo y con la fórmula de Margrabe (orden 2).

`out['error']` acota el error de cada salida respecto al problema semidiscreto, a partir de los residuos de las dos ejecuciones y con constantes que no dependen de la malla ([demostración](note/greeks_bound.pdf)). En el ejemplo, con tolerancia 1e-6, garantiza un error menor que 0,034 en todas las derivadas respecto a los parámetros; el real es 2e-5. Para delta, gamma y theta la cota es válida, pero demasiado pesimista para usarla. No incluye el error de la malla ni el de redondeo.

### Relación con trabajos anteriores

No es un método nuevo. Hasta donde sabemos, lo propio es la aplicación a opciones multiactivo y la comparación reproducible.

- **Cálculo adjunto en los nodos del contorno, con un espacio de Krylov común a todos los desplazamientos:** Bakhos, Saibaba y Kitanidis, *J. Comput. Phys.* 299 (2015), 940–954 ([arXiv:1409.2556](https://arxiv.org/abs/1409.2556)), para problemas inversos parabólicos. Usan FOM y GMRES flexibles.
- **Todas las griegas con un adjunto de la EDP:** Capriotti, Jiang y Macrina, *Int. J. Financ. Eng.* 2 (2015), 1550039.
- **Gradiente conjugado con desplazamiento complejo:** McLean y Thomée, *ANZIAM J.* 53 (2011), 134–155 ([arXiv:1111.5105](https://arxiv.org/abs/1111.5105)).
- **Integral de contorno en Black–Scholes y Heston:** in 't Hout y Weideman, *SIAM J. Sci. Comput.* 33 (2011), 763–785.
- **Contorno parabólico:** Weideman y Trefethen, *Math. Comp.* 76 (2007), 1341–1356.
- **COCG desplazado:** Takayama et al., *Phys. Rev. B* 73 (2006), 165108.

El precio equivale a la exponencial de Lanczos sin almacenar la base. Volatilidad constante. Desarrollado con asistencia de Claude (Anthropic).
