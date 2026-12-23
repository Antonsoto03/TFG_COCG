# TFG_COCG

Método **Conjugate Orthogonal Conjugate Gradient** (COCG) para sistemas lineales con matriz compleja simétrica no hermitiana.

| Ruta | Contenido |
|---|---|
| `TFG_AntónSotoMartínez_Final.pdf` | TFG original (USC, 2025) |
| `cocg.m`, `prinCOCG.m`, `rnd_csPD.m`, `mmread.m` | Código MATLAB. `cocg.m` y `prinCOCG.m` están corregidos respecto al TFG; la versión original está en el historial de git. Probados en GNU Octave 11.3, no en MATLAB |
| `python/csym.py` | COCG (con precondicionador y suavizado QMR) y COCR |
| `python/test_csym.py`, `python/run_experiments.py` | Tests y generación de todas las tablas y figuras |
| `note/cocg_note.pdf` | Nota técnica en inglés |

```
pip install numpy scipy matplotlib pytest
cd python
python -m pytest
python run_experiments.py      # unos 3 minutos
cd ../note && pdflatex cocg_note && pdflatex cocg_note
```

**Aviso.** Los ficheros `young*.mtx` declaran `symmetric`, pero sus datos no son simétricos; véase la sección 5 de la nota.
