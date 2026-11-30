#!/usr/bin/env python3
"""
C2 y C3: separa las etiquetas del eje y, y avisa de la profundidad sin corregir.

EL PROBLEMA
  El alto estaba fijo y el numero de filas no:
    C2  alto 150 mm / 56 filas  = 2.7 mm por fila
    C3  alto 220 mm / ~105 filas = 2.1 mm por fila
  A 7 pt una etiqueta necesita ~3.5 mm para no solaparse. C3 esta peor porque
  tiene casi el doble de filas y solo un 47 % mas de alto.

EL ARREGLO
  Calcular el alto desde el numero de filas, como ya se hizo en C4 el 21 nov:
    ALTO = margen fijo (titulo, ejes, pie) + n_filas * mm_por_fila
  Asi no se vuelve a romper cuando cambien los datos. `fig.height` queda a mano
  porque la cabecera del chunk no puede leer una variable calculada dentro de
  ese mismo chunk; solo afecta a la vista previa del HTML, no al fichero.

Y DE PASO
  C2 muestra las profundidades SIN corregir. Sus dos primeras filas son
  Verdadero y Chaq-like, los dos del pico terminal de rRNA: ahi Chaq-like sale
  sobre 1,000x cuando su profundidad corregida es 60x. Se anade el aviso al pie
  para que la figura no contradiga al texto.

Tiene que estar en el mismo directorio que cobertura.qmd.
No escribe nada si algun aserto falla. Deja cobertura.qmd.bak_espaciado.

    python3 parche_c2c3_espaciado.py
"""

import os
import shutil
import sys

QMD = "cobertura.qmd"

if not os.path.exists(QMD):
    sys.exit(f"ERROR: no encuentro {QMD} en {os.getcwd()}")

with open(QMD, "rb") as fh:
    crudo = fh.read()
crlf = b"\r\n" in crudo
nl = "\r\n" if crlf else "\n"
texto = crudo.decode("utf-8").replace("\r\n", "\n")

CAMBIOS = [
    # ------------------------------------------------------------------ C2
    (
        "C2: alto del chunk",
        "```{r g-depth-per-virus, fig.height = 6.5}",
        "```{r g-depth-per-virus, fig.height = 11.6}",
    ),
    (
        "C2: alto calculado por numero de filas",
        "pc2 <- ggplot(pos, aes(profundidad, nombre)) +",
        """# Alto por numero de filas: 4.2 mm cada una mas el margen fijo del titulo,
# el eje x y el pie. Con alto fijo las etiquetas se solapan en cuanto crece el
# catalogo, que es lo que pasaba a 150 mm con 56 filas (2.7 mm por fila).
N_C2    <- nlevels(pos$nombre)
ALTO_C2 <- 60 + N_C2 * 4.2

pc2 <- ggplot(pos, aes(profundidad, nombre)) +""",
    ),
    (
        "C2: pie con el aviso de profundidad sin corregir",
        """       x = "mean depth (×, log scale)", y = NULL) +
  theme(panel.grid.major.y = element_blank(), plot.margin = margin(5, 60, 5, 5))""",
        """       x = "mean depth (×, log scale)", y = NULL,
       caption = str_wrap(paste0(
         "Mean depth is inflated where the contig carries host ribosomal RNA at one end, which affects 13 of the ",
         "106 viral vOTUs. Verdadero virus and Chaq-like virus are shown here uncorrected; excluding the terminal ",
         "windows their values are 1,024× and 60×. Guadeloupe mosquito virus needs no correction. See Methods."),
         width = 110)) +
  theme(panel.grid.major.y = element_blank(), plot.margin = margin(5, 60, 5, 5),
        axis.text.y = element_text(size = 7.5))""",
    ),
    (
        "C2: guardar con el alto calculado",
        'guardar_cob(pc2, "C2_depth_per_virus", alto = 150, ancho = 200)',
        'guardar_cob(pc2, "C2_depth_per_virus", alto = ALTO_C2, ancho = 200)',
    ),
    # ------------------------------------------------------------------ C3
    (
        "C3: alto del chunk",
        "```{r g-completeness, fig.height = 9}",
        "```{r g-completeness, fig.height = 19.4}",
    ),
    (
        "C3: alto calculado por numero de filas",
        "pc3 <- ggplot(comp, aes(coalesce(completeness, 0), fila, fill = calidad)) +",
        """# Igual que en C2: 4.0 mm por fila (el eje va a 7 pt) mas el margen fijo, que
# aqui es mayor porque hay leyenda y pie. A 220 mm con ~105 filas quedaban
# 2.1 mm por fila y las etiquetas se montaban unas sobre otras.
N_C3    <- nrow(comp)
ALTO_C3 <- 72 + N_C3 * 4.0

pc3 <- ggplot(comp, aes(coalesce(completeness, 0), fila, fill = calidad)) +""",
    ),
    (
        "C3: guardar con el alto calculado",
        'guardar_cob(pc3, "C3_completeness", alto = 220, ancho = 200)',
        'guardar_cob(pc3, "C3_completeness", alto = ALTO_C3, ancho = 200)',
    ),
]

for rotulo, viejo, nuevo in CAMBIOS:
    n = texto.count(viejo)
    assert n == 1, (f"{rotulo}: esperaba 1 coincidencia, encontre {n}. "
                    f"El chunk no esta como esperaba.")

for rotulo, viejo, nuevo in CAMBIOS:
    texto = texto.replace(viejo, nuevo)
    print(f"  ok  {rotulo}")

shutil.copy2(QMD, QMD + ".bak_espaciado")
with open(QMD, "w", encoding="utf-8", newline=nl) as fh:
    fh.write(texto)

print()
print("  C2: 56 filas -> alto ~295 mm (4.2 mm por fila)")
print("  C3: ~105 filas -> alto ~492 mm (4.0 mm por fila)")
print(f"  finales de linea: {'CRLF' if crlf else 'LF'} (preservados)")
print(f"  copia de seguridad: {QMD}.bak_espaciado")
print("ok")
