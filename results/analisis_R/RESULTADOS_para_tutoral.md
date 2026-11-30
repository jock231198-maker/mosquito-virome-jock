# Resultados para el Tutoral 3 — rama de 500 bp y nivel B de ARN pequeño

Traspaso del chat técnico al chat de redacción. **Fecha: 26 nov 2026**
(actualización mayor sobre la versión del 21 nov).
Las cifras del 21 nov están verificadas contra las figuras renderizadas de ese
día sobre `datos_v4` y `datos_cobertura_v2`. Lo añadido el 26 nov lleva su
propia referencia.

> **§7 pasó de tres bloqueos a uno.** Se resolvieron la profundidad media de los
> tres virus y el mecanismo del caso *Palmetto*. Queda solo el nombre de
> *Verdadero virus*.

**Lo nuevo del 26 nov, en una línea cada cosa:**

- **47 virus distintos**, no 56 nombres (§3b)
- **Dos artefactos de rRNA**, con mecanismo medido — explican la *Wolbachia* y
  los picos terminales (§5b)
- **Profundidades corregidas** de *Verdadero*, *Chaq-like* y *Guadeloupe* (§7)
- **Los 8 discordantes del nivel B**: ningún arbovirus (§4b)
- Las dos figuras de Kraken2 pasan a **suplementario** (§8)

---

## 1. El catálogo

Cifras de `04_funnel`, todas comprobadas:

| etapa | n |
|---|---|
| Contigs de la unión (5 ensambladores) | **43,894** |
| Virales según geNomad | **8,752** |
| vOTUs (CD-HIT-EST, 95 % id, 85 % cob.) | **5,899** |
| vOTUs virales (`es_virus`) | **106** |
| Taxones virales por nombre (especies y «-like») | **59** |
| **Virus distintos por secuencia** (26 nov) | **47** |

Vía paralela: DIAMOND sobre los 43,894 contigs llama **363** virales, e incluye
virus que geNomad no vio (un nudivirus en M71, *Guadeloupe mosquito virus*).

**Declarar en métodos:** lo que se reporta como «virus» es **`es_virus` = 106**,
no el veredicto de nr por separado (98). Las figuras ya usan 106 de forma
consistente.

### Comprobaciones cruzadas que cierran

- Las 13 clases de `05_classification` suman **5,899** exacto.
- Las cinco clases virales suman **106**, y el panel de familias también.
- Las filas de `06_prevalence` son **59**, igual que el «Viral taxa» del embudo.
- Los 37 contigs de buena calidad de CheckV son **3 + 13 + 21**.

---

## 2. Composición del catálogo

De `05_classification`. **El 87 % del catálogo no es viral**, y eso es el
resultado, no un problema: es lo que justifica el arbitraje y el cribado.

| clase | vOTUs | |
|---|---|---|
| `huesped` | 3,595 | |
| `ADN_descartado` | 980 | familias de virus ADN, descartadas |
| `oscura` | 677 | sin acierto en ninguna base |
| `rRNA` | 173 | |
| `EVE_genoma` | 162 | en AaegL5 a ≥ 50 % |
| `celular_otro` | 120 | bacteria, hongo, planta, metazoo |
| `EVE_candidato` | 65 | ausentes de la referencia; lo decide el ARN pequeño |
| `identificado` | 58 | ≥ 90 % nt |
| `divergente` | 22 | |
| `evidencia_debil` | 21 | solo acierto nt corto |
| `pariente` | 13 | candidatas a especie nueva |
| `pariente_debil` | 12 | |
| `viral_solo_nr` | 1 | |
| **total** | **5,899** | |

### Familias de las 106 virales

Rhabdoviridae 16 · Phenuiviridae 7 · Partitiviridae 7 · Xinmoviridae 6 ·
Chuviridae 6 · Inseviridae 5 · Spiciviridae 3 · Flaviviridae 3 · nueve familias
con 1 (Zimmerviridae, Tombusviridae, Sedoreoviridae, Orthototiviridae,
Orthomyxoviridae, Nodaviridae, Lispiviridae, Iflaviridae, Fiersviridae) ·
**sin familia asignada 44**.

**44 de 106 (41 %) sin familia** es un dato en sí: la fracción del viroma que no
encaja en la taxonomía existente.

⚠️ El §5.1b de `RESUMEN_min500.md` dice «6 vOTUs de Spiciviridae» y «3 de
Orthototiviridae»; la figura da 3 y 1. Hay que resolver cuál cuenta qué antes de
escribir esa frase.

### Calidad de ensamblaje

De `03_checkv`: de los 8,752 contigs virales, el **94 % queda «no determinado»**
—fragmentos sin genes de referencia—, y solo **37** alcanzan calidad media o
mejor: **3 completos, 13 de alta y 21 de media**. Por ensamblador: SPAdes
rnaviral 18, MEGAHIT 13, rnaSPAdes 3, Trinity 2, SPAdes metaviral 1.

Es una limitación honesta del metatranscriptoma de mosquito entero y conviene
decirla así, no esconderla.

---

## 3. Prevalencia

De `06_prevalence`. Criterio de presencia: **≥ 70 % del genoma cubierto a ≥ 1×**
en cada pool. 22 pools, ordenados por fecha de colecta.

Los más extendidos:

| especie | pools |
|---|---|
| *Verdadero virus* 🔴 | 19/22 |
| *Chaq-like virus* | 19/22 |
| *Hattula totivirus 3*-like (59 % aa) | 18/22 |
| *Hattula totivirus 3*-like (45 % aa) | 16/22 |
| *Parramatta River*-like virus (76 % aa) | 15/22 |
| *Guadeloupe mosquito virus* | 15/22 |
| *Liao ning*-like virus (84 % aa) | 14/22 |
| *Pedras lispivirus*-like (36 % aa) | 13/22 |
| *Bafoussam mosquito rhabdovirus*-like (62 % aa) | 13/22 |
| *Aedes anphevirus* | 13/22 |

Y los que importan por otras razones: ***Aedes aegypti totivirus*** 5/22,
***Palmetto toti-like virus*** 4/22, **CFAV** 2/22, ***Phasivirus phasiense***
(PCLV) **1/22**. Tres fagos, 1/22 cada uno.

**Convención de nomenclatura, que va en el pie de figura y en métodos:** «X-like
(NN % aa)» es *un pariente de X por debajo del 90 % de identidad de nucleótido,
con su identidad de aminoácido entre paréntesis; no es una detección de X*. Ojo
con la colisión: *Chaq-like virus* y *Aedes binegev-like virus 1* llevan «like»
en su **nombre oficial de especie** — lo que marca a los parientes del proyecto
es el sufijo `(NN % aa)`.

---

## 3b. 47 virus distintos, no 56 nombres (26 nov)

Documento completo: `claude/RESULTADO_recuento_entidades.md`.

Contar por nombre de anotación falla en las dos direcciones a la vez: un nombre
repartido en varias secuencias (fragmentación), y una secuencia bajo varios
nombres. La unidad correcta es la **componente conexa de la unión de las dos
relaciones**: dos vOTUs son el mismo virus si comparten grupo de secuencia **o**
comparten nombre.

```
103 vOTUs virales de artrópodo
 56 nombres de anotación   <- lo que dicen las figuras
 77 grupos de secuencia    <- NO es un recuento de especies
 47 virus distintos        <- 15 especies descritas + 32 parientes
```

Los 77 son **más** que los 56: **la fragmentación le gana a la redundancia**. El
catálogo no está inflado por copias duplicadas, está roto en pedazos.

**Los 8 nombres de más.** Cuatro casos son el mismo grupo de secuencia con dos
valores de identidad distintos — **el sufijo `(NN % aa)` está creando especies**:
los cuatro *Mos8Chu0 chuvirus-like* (60/81/82/84 %), *Hattula totivirus 3*-like
(45/53 %), *Atrato Retro-like*-related (66/67 %) y *Culex mosquito virus 1*-like
(45/46 %). Dos casos son dos referencias sobre la misma secuencia
(*Bafoussam*/*Ohlsdorf*, *Atrato Rhabdo-2*/*Grenada-1*). Y uno son dos segmentos
del mismo virus sin similitud mutua (*Verdadero*/*Chaq-like*).

**Ninguna de las especies descritas pierde identidad**: los seis grupos mezclados
son todos `-like`/`-related`. El recorte cae entero en los parientes.

**15 especies descritas, no 12.** La diferencia son tres cuyo nombre oficial
contiene «-like»: *Palmetto toti-like virus*, *Aedes binegev-like virus 1* y
*Enontekio iflavirus-like*.

**La fragmentación, en cifras.** `kb_suma` suma una longitud por grupo de
secuencia, no por vOTU:

| entidad | grupos | kb_suma | genoma esperado | lectura |
|---|---|---|---|---|
| *Phasivirus phasiense* (PCLV) | 7 | 8.4 | ~11.6 (L+M+S) | un virus al 72 % |
| *Palmetto toti-like virus* | 6 | 4.1 | ~7 | un virus al 58 %, **6 piezas ≤1 kb** |
| *San Gabriel mononegavirus* | 6 | 7.4 | ~11–12 | un virus al 60 % |
| *Verdadero virus* | 3 | 5.8 | ~5 | **los tres segmentos** |
| *Guadeloupe mosquito virus* | 2 | 5.3 | ~11.6 | M + S, **falta el L** |
| *Aedes* binegev-like 1 | 7 | 10.5 | ~9–10 | **incierto**, justo por encima |

**Párrafo para el documento:**

> El catálogo contiene 103 vOTUs virales de artrópodo. Agrupadas por similitud de
> secuencia y resueltas contra la anotación, corresponden a **47 virus distintos**,
> de los cuales 15 coinciden con especies descritas y 32 son parientes
> divergentes. El recuento por nombre de anotación da 56 porque ocho nombres son
> redundantes.

**Dos observaciones que valen para la discusión:**

- *Aedes* anphevirus tiene un contig de **15.5 kb** y el genoma del anphevirus
  son ~12.4 kb. Un contig más largo que el genoma es flanco del hospedero: **el
  ensamblado apoya el EVE por su cuenta**, con independencia del ARN pequeño.
- Las 4 vOTUs del anphevirus caen en **un solo grupo de secuencia**: un EVE
  derivado del virus se alinea con él. El agrupamiento por secuencia **no separa
  virus de EVE, y no debe** — eso lo hace el ARN pequeño. Para contar virus son
  uno; para el veredicto de replicación son dos vOTUs con perfiles opuestos.

---

## 4. El nivel B de ARN pequeño

26 librerías, catálogo anclado a las 5,899 vOTUs, 355 vOTUs interpretables más
el control.

### La calibración pasa

El control positivo —`EVE_CFAV_AaegL5_chr1_469224864_469225891`, el locus
derivado de CFAV extraído del propio AaegL5, 1,028 nt— sale **`EVE_NIRVS` en 26
de 26 librerías**. Sin eso no se interpreta nada, y así estaba escrito de
antemano.

### Las dos técnicas coinciden — el resultado metodológico principal

| | n | por encima del umbral | réplica o MIXTO |
|---|---|---|---|
| motivos de virus | 112 | 54 | **19 (35 %)** |
| motivos de EVE | 221 | 156 | **5 (3.2 %)** |

Once veces más réplica en lo que el ARN largo llamó virus. Y los **157
`EVE_genoma`** —los que salieron del criterio `frac_en_genoma ≥ 0.5`— tienen
**cero réplica y cero MIXTO** (reproducido el 26 nov).

Dos técnicas independientes, que miden cosas distintas (cobertura del
transcriptoma frente a perfil de tamaño y hebra del ARN pequeño), de acuerdo
sobre 157 vOTUs sin una sola contradicción. **Esto es lo que sostiene el
criterio de EVE del pipeline**, y reemplaza al CV, que se retiró por estar
confundido con la profundidad.

### CFAV: virus y EVE separados

| vOTU | largo | réplica | EVE | bajo umbral | consenso |
|---|---|---|---|---|---|
| `M72_S20__rnaviral__NODE_2` | 10,680 bp | 2 pools | 0 | 23 | **réplica** |
| `M72_S20__rna__NODE_3` | 5,398 bp | 1 | 22 | 1 | MIXTO |

El de 10,680 bp es prácticamente el genoma completo de CFAV (~10.7 kb). Mismo
`nombre_virus` en la tabla final, comportamiento opuesto. **Y el ARN largo da
CFAV en 2/22, el mismo número** — dos técnicas, la misma cifra.

### PCLV: el EVE confirmado, el virus indecidible

| | ARN largo | ARN pequeño |
|---|---|---|
| 7 segmentos de *P. phasiense* | **1 de 22** pools, 5–16× | 6–165 lecturas, por debajo del umbral |
| EVE `M1_S1__megahit__k119_9737` | **21 de 22**, **1,115×**, `frac_gen` 0.714 | **`EVE_NIRVS` 26/26**, polaridad 0.0000 |

PCLV está en un solo pool a 5–16×: no hay material para un perfil, y el ARN
pequeño **no puede pronunciarse sobre el virus**. Es una limitación, no un
hallazgo —ausencia de evidencia, no evidencia de ausencia. El **EVE sí queda
decidido por dos vías**, y es la figura `C6_pclv_vs_eve`.

> Añadido el 26 nov: las 7 secuencias de PCLV **no están relacionadas entre sí
> porque son trozos distintos del mismo genoma trisegmentado**, no siete virus.
> Suman 8.4 kb de los ~11.6 de L+M+S. Eso cierra una pregunta que estaba abierta.

### HTV y el `ambiguo`: multimapeo

Las cuatro vOTUs de HTV salen `ambiguo` en 26/26 por polaridad intermedia. Y al
mirar el `ambiguo` entero (2,098 filas de los 355): el **87 % son genómicas** y
el **70 % genómicas con siRNA de las dos hebras**. Parecía una categoría nueva
—un locus procesado por la vía del siRNA— pero no lo es:

| grupo | n | `frac_unica` | loci genómicos |
|---|---|---|---|
| ambiguo bihebra | 1,466 | **0.103** | **49.2** |
| ambiguo una hebra | 352 | 0.285 | 8.7 |
| EVE_NIRVS una hebra | 2,147 | 0.218 | 8.2 |

El 10 % de las lecturas son únicas y la mediana es de 49 loci: **la señal
bihebra es multimapeo**, las lecturas vienen de decenas de copias del genoma y
la hebra se promedia sola. La frase correcta es «no se resuelve porque las
lecturas no son únicas».

---

## 4b. Los 8 discordantes: ningún arbovirus (26 nov)

Los `EVE_candidato` y `evidencia_debil` que el ARN pequeño llama replicativos.
Script: `nivelB_discordantes.py`.

**Ninguno lleva nombre de arbovirus.** Ni dengue, ni Zika, ni Oropouche. Era el
punto más sensible del documento y no bloquea.

**Las dos técnicas los separan igual**, que es el resultado que se puede
escribir:

| | con perfil de réplica | con perfil de EVE |
|---|---|---|
| `EVE_candidato` | `frac_en_genoma` 0.012–0.035 (mediana **0.015**) | 0.000–0.467 (mediana **0.333**) |
| `evidencia_debil` | **0.000** las tres | 0.222–0.364 |

El máximo de los rescatados queda diez veces por debajo de la mediana de los que
dan EVE. **El ARN pequeño confirma una distinción que el ARN largo ya
insinuaba.**

**Pero los 5 `EVE_candidato` son débiles y hay que reportarlos como tales.** Dos
de los cinco **no tienen ni una librería llamada réplica** —su consenso es
«replica» por una sola llamada de `virus_mas_piRNA`— y el resto está dominado
por `ambiguo` (25, 25, 22 de 26), que es multimapeo. **Reportarlos como
indecididos, no como rescatados**, con el reparto por librería a la vista.

**Los 3 `evidencia_debil` son lo contrario.** Dos de ellos dan réplica en **20 y
22 de 26 librerías**, con cero llamadas de EVE, `frac_en_genoma` = 0, y están en
20 pools. Y tienen familia asignada:

| vOTU | largo | familia | réplica | pools |
|---|---|---|---|---|
| `M1_S1__megahit__k119_10201` | 1,469 bp | **Partitiviridae** | 22/26 | 20 |
| `M21_S29__megahit__k119_1227` | 1,323 bp | **Phenuiviridae** | 20/26 | 20 |
| `M48_S5__megahit__k119_37` | 4,683 bp | Inseviridae | 3/26 | 5 |

*Verdadero* es un partitivirus; *Guadeloupe* y PCLV son fenuivirus. **Lo más
probable es que los dos primeros sean segmentos de virus que ya están en el
catálogo y que el suelo de identidad tiró.**

> **Recomendación: no meter esto en el documento del 30.** Es demasiado jugoso
> para despacharlo en tres días, y mal contado se lee como que el catálogo pierde
> segmentos. Dejarlo como línea abierta, y perseguirlo después del tutoral junto
> con la rama de COBRA.

---

## 5. El párrafo de métodos más fuerte que tienes

Cinco métricas de este análisis resultaron **confundidas con otra variable**, y
las cinco se detectaron igual: **midiendo el confusor en lugar de suponerlo**.

| métrica | confundida con | cómo se vio |
|---|---|---|
| CV de la profundidad | la profundidad | el CV medio sube monótonamente con la profundidad en las 333 vOTUs con perfil |
| `frac_pi` | la composición piRNA/siRNA de la librería | el control va de 0.46 a 0.87 **sobre la misma referencia** |
| `pico21` | la ventana de comparación | comparaba 21 nt solo contra 18–23 e ignoraba el tramo piRNA; corregido, 6,917 filas cambiaron de `si` a `no` y **ninguna al revés** |
| polaridad | el multimapeo entre copias genómicas | `frac_unica` 0.10 y 49 loci en las filas bihebra |
| **asignación taxonómica** (26 nov) | **la conservación del rRNA** | la señal de *Wolbachia* no sigue al clasificador: aparece en 20 de 22 muestras, con amplitud de cobertura del 0.32 % y cepa aleatoria entre supergrupos |

Y un sexto punto que va con ellas: **el control tiene `frac_unica` = 1.0000
frente a 0.10–0.28 del catálogo**. Valida la puerta pero **no es representativo
de la dificultad real**, y eso hay que decirlo.

Esto es el argumento de que los criterios se validaron contra un control
positivo preinscrito **y contra el propio confusor**, no contra la intuición.

---

## 5b. El rRNA no depletado produce dos artefactos (26 nov)

Documentos: `claude/RESULTADO_wolbachia_artefacto.md` y
`claude/RESULTADO_rrna_dos_artefactos.md`.

**SortMeRNA queda retirada del pipeline hasta nuevo aviso.** Las librerías de
esta versión de los datos no están ni estarán depletadas de rRNA. Eso produce
**dos artefactos independientes, en dos niveles distintos del análisis**:

| nivel | artefacto | magnitud |
|---|---|---|
| asignación de lecturas | rRNA **bacteriano** asignado a *Wolbachia* por Kraken2 y amplificado por Bracken | hasta el **16 %** de las lecturas no-hospedero de un pool |
| ensamblaje | rRNA **eucariota del mosquito** fusionado a los extremos de contigs virales | picos terminales de **100 000×**, 13 de 106 vOTUs |

**Son limitaciones permanentes de esta versión de los datos, no pendientes.** Hay
que escribirlas así: una limitación declarada como definitiva, medida y acotada
es mucho más defendible que una que parece que se va a arreglar.

**La *Wolbachia*, en corto:** 240 contigs alinean contra 355 genomas completos de
*Wolbachia*; **los 240 son el gen ribosomal 23S**, ocupan una única ventana de
~2.5 kb por referencia, cubren como máximo el **0.32 %** del genoma, y aparecen
en 20 de 22 pools incluidos los que Kraken2 daba como negativos. La identidad del
90–97 % dice que el origen no es *Wolbachia*. **No hay *Wolbachia* en ningún
pool.**

Conviene saberlo porque el contexto geográfico es real y un revisor de Yucatán
lo conoce: hubo una liberación IIT-SIT de machos con wAlbB en **San Pedro
Chimay** (2019), y *Ae. albopictus* nativo de la periferia de Mérida lleva
wAlbA+wAlbB al 40–76 %. **Ninguna de las dos explica nada aquí**, y los sitios de
este estudio no coinciden con los de la liberación.

**Los picos terminales:** `barrnap --kingdom euk` encuentra **5.8S rRNA** en los
extremos, y cada secuencia de pico casa con **184 a 624 contigs** del union —no
son extremos conservados de segmentos, que pegarían contra tres o cuatro. **12 de
las 13 vOTUs afectadas son contigs de MEGAHIT**: el artefacto es en la práctica
específico del ensamblador.

> **Nota de método que casi cuesta el resultado:** el reino de `barrnap` importa.
> Para la *Wolbachia* hacía falta `bac`; para los picos terminales, `euk`. Correr
> el equivocado da un negativo que parece concluyente y no lo es.

---

## 6. Limitaciones a declarar

No son problemas pendientes: son cosas que el informe tiene que decir.

1. **Las cuatro especies nuevas no tienen apoyo de ARN pequeño**: sus 11 vOTUs
   están todas por debajo del umbral.
2. **Tres de las cuatro son singletons**: *Sinu virus* 1/22, *High Island virus*
   1/22, *Grenada mosquito rhabdovirus 1* 1/22. Solo *Palmetto toti-like virus*
   llega a 4/22. Describir una especie nueva desde un solo pool es una
   afirmación débil y conviene presentarla como tal.
3. **Los «-like»**: 24 de 34 por debajo del umbral de ARN pequeño, cero réplica.
4. **94 % de los contigs virales sin calidad determinable** por CheckV.
5. **41 % de las vOTUs virales sin familia asignada.**
6. **Multimapeo**: `frac_unica` del catálogo 0.10–0.28.
7. **ARN pequeño**: adaptador ya recortado en los ficheros recibidos, sin filtro
   de longitud mínima ni información de calidad (son FASTA); se analizaron las
   lecturas de 18–35 nt. El análisis es el de **smallRNA-Metavir**, citado por su
   nombre.
8. **El nivel A se hizo contra el catálogo de 748 vOTUs (≥ 1 kb) y el nivel B
   contra el de 5,899 (≥ 500 bp).** Declararlo así en métodos.
9. **(26 nov) Las librerías no están depletadas de rRNA**, y SortMeRNA queda
   retirada del pipeline. Es permanente en esta versión de los datos, con dos
   consecuencias medidas: la composición de Kraken2 no sostiene ningún taxón
   concreto sin verificación a nivel de contig, y 13 de 106 vOTUs llevan rRNA del
   hospedero en un extremo. Ver §5b.
10. **(26 nov) El recuento por nombre de anotación sobrestima**: 56 nombres
    corresponden a 47 virus. Ver §3b.

---

## 7. 🔴 Lo que NO se puede escribir todavía

**Solo queda una cosa.**

**El nombre *Verdadero virus*.** Sale 19/22 y es de los más abundantes del
catálogo, pero hay que confirmar que es un taxón real antes de ponerlo en una
tabla.

### ✅ Resuelto el 26 nov — profundidad media de los tres virus

El pico terminal era rRNA del hospedero (§5b). La media recortada excluye las
ventanas por encima de 20× la mediana y **ya se puede reportar**:

| virus | media antigua | **a reportar** | inflado |
|---|---|---|---|
| *Verdadero virus* | 11 209× | **1 024×** | 10.9× |
| *Verdadero* RNA1 | 6 787× | **163×** | 41.7× |
| *Chaq-like virus* | 5 689× | **60×** | 94× |
| *Guadeloupe mosquito virus* | 4 037× | **4 037×** | **1.0, sin corrección** |

*Guadeloupe* nunca tuvo el problema: su pico máximo es 19× la mediana, por debajo
del corte.

**Pie de figura / métodos:** *profundidad mediana, o media excluyendo las
ventanas terminales, por contaminación de ARN ribosomal del hospedero en los
extremos de los contigs (13 de 106 vOTUs virales, 12 de ellas ensambladas con
MEGAHIT).*

### ⚠️ Parcialmente resuelto — porcentaje de cobertura de *Palmetto*

**El mecanismo sí está resuelto**: *Palmetto* son **6 grupos de secuencia no
solapados que suman 4.1 kb, todas las piezas ≤1 kb**. No hay nada raro con la
referencia — el ensamblado está triturado, con todas las piezas pegadas al piso
de 500 bp del catálogo. Eso también explica por qué no da un perfil de
profundidad utilizable.

**Lo que sigue sin cerrar es el denominador**: contra un Totiviridae de ~7–7.6 kb
son ~54–58 %; contra los ~9.1 kb que implica el `completeness` de CheckV, ~45 %.
Se puede escribir **el mecanismo y el rango**, declarando la incertidumbre del
genoma de referencia. Lo que no se puede dar es una cifra única sin salvedad.

---

## 8. Figuras disponibles

Las de `figuras.qmd` se re-renderizaron el **26 nov**; las de `cobertura.qmd`
siguen siendo las del 21 nov.

**`results/analisis_R/figuras/`** — de `figuras.qmd` sobre `datos_v4`

| fichero | qué muestra | dónde encaja |
|---|---|---|
| `01_reads` | lecturas por etapa del preprocesado | Métodos / Resultados 1 |
| `02_assembly` | métricas de ensamblaje | Resultados 1 |
| `03_checkv` | calidad CheckV, con los 37 buenos en panel aparte | Resultados 1 |
| `04_funnel` | el embudo 43,894 → 106 | **Resultados 1, figura de apertura** |
| `05_classification` | las 13 clases y las familias | **Resultados 2** |
| `06_prevalence` | prevalencia por especie y pool | **Resultados 3, figura central** |
| `06b_assembly_vs_mapping` | ensamblaje frente a mapeo | Resultados 3 |
| `07_richness` | riqueza por pool | Resultados 3 |
| `08_kraken2` | composición bacteriana y eucariota | **Suplementario** (26 nov) |
| `08b_kraken2_heatmap` | los 50 taxones más abundantes, mapa de calor | **Suplementario** (26 nov) |

**Las dos de Kraken2 pasan a suplementario**, citadas desde Métodos como la
evidencia de la limitación de rRNA. Su pie dice que ningún taxón concreto se
sostiene sin verificación a nivel de contig, y una figura con ese pie no es un
resultado de composición microbiana: es un control de calidad. En Resultados
competía con las figuras virales y restaba más de lo que sumaba.

**`results/analisis_R/figuras_cobertura/`** — de `cobertura.qmd`

| fichero | qué muestra | dónde encaja |
|---|---|---|
| `C1_breadth_vs_depth` | amplitud frente a profundidad | Resultados 3 |
| `C2_depth_per_virus` | profundidad por virus | Resultados 3 |
| `C3_completeness` | completitud | Resultados 3 |
| `C4_profiles_viruses` | perfiles de los 15 virus más extendidos | Resultados 3 |
| `C5_profiles_eves` | perfiles de EVE, para comparar | **Resultados 4, EVE** |
| `C6_pclv_vs_eve` | PCLV y su EVE, eje compartido | **Resultados 4, figura clave** |

⚠️ `C2_depth_per_virus` y `C4_profiles_viruses` muestran las profundidades
**sin corregir**. Si se usan, el pie tiene que remitir a §7.

**No existe ninguna figura del ARN pequeño.** Hay material para dos y están sin
hacer: los 355 por motivo × clase, y CFAV virus frente a EVE.

---

## 9. Dónde está cada cosa

- `claude/RESULTADO_recuento_entidades.md` — el recuento de 47 virus, con las
  fusiones, la fragmentación por entidad y el método reproducible.
- `claude/RESULTADO_wolbachia_artefacto.md` — la *Wolbachia* como artefacto de
  rRNA, con las hipótesis externas descartadas y lo que se hizo con la figura 08.
- `claude/RESULTADO_rrna_dos_artefactos.md` — los dos artefactos de rRNA bajo una
  causa, y las profundidades corregidas.
- `claude/RESULTADO_nivelB_fase2.md` — el nivel B entero, con los tres parches
  de la puerta y sus números.
- `claude/INVENTARIO_figuras.md` — las figuras, qué se arregló en cada una y por
  qué, y lo de renderizar siempre en la misma máquina.
- `claude/RESUMEN_min500.md` — la rama de 500 bp: §5.3 especies nuevas, §5.4b
  PCLV frente a EVE, §5.5 composición, §5.6 los *ghost species*, §8 pendientes.
- `claude/PLAN_nivelB_fase2.md` — el diseño preinscrito del nivel B.

---

## 10. Líneas abiertas — después del tutoral, no para el 30

1. **Dos contigs sin nombre** replicando en 20 de 22 pools, de las familias
   exactas de *Verdadero* (Partitiviridae) y *Guadeloupe* (Phenuiviridae).
   Probables segmentos perdidos. Ver §4b.
2. **Recortar los extremos de las 13 vOTUs** con rRNA y volver a mapear, para
   tener profundidades limpias sin corrección estadística.
3. **Reanclar el nivel A** a las 5,899 (1–2 h).
4. **El intercambio M41/M48**, sin confirmar desde el 19 oct.
5. **Las dos columnas `frac_en_genoma`** significan cosas distintas y se llaman
   igual: en `nivelB_objetivos_anotados.tsv` es la alineación del *contig* a
   AaegL5; en `nivelB_clases.tsv` col 26 es la fracción de *lecturas* de 18–35 nt
   que también casan con AaegL5. Renombrar una.
