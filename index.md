# GeneExprLupusMx <a href="https://eveliacoss.github.io/GeneExprLupusMx/"><img src="man/figures/logo.png" align="right" height="138" alt="Logo de GeneExprLupusMx" /></a>

## Explorando el lupus en México: datos abiertos y análisis reproducibles en R

`GeneExprLupusMx` es un paquete de datos en R, bilingüe y reproducible,
que integra perfiles transcriptómicos y metadatos clínicos de mujeres
mexicanas con **lupus eritematoso sistémico (SLE)** y controles sanas.
Incluye la expresión génica de *monocitos, células dendríticas derivadas
de monocitos (moDC) y células dendríticas tolerogénicas (tolDC)* de 33
voluntarias (10 controles y 23 pacientes; 99 muestras), junto con
lecciones que reproducen, paso a paso, las figuras del artículo
original, [*Gene expression profiling of dendritic cell tolerance
dysfunction in women with systemic lupus
erythematosus*](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1771959/full)
(Hernández-Ledesma, Coss-Navarrete *et al.*, 2026, *Front. Immunol.*).

- **Uso educativo:** recurso didáctico en bioinformática, inmunología y
  ciencias biomédicas.
- **Análisis reproducibles:** datos, *checkpoints* y scripts
  (`data-raw/`) para replicar las figuras y análisis del estudio.
- **Ciencia abierta:** hace visibles y reutilizables datos biomédicos
  generados en América Latina.

## Exploring lupus in Mexico: open data and reproducible analysis in R

`GeneExprLupusMx` is a bilingual, reproducible R data package that
integrates transcriptomic profiles and clinical metadata from Mexican
women with **systemic lupus erythematosus (SLE)** and healthy controls.
It includes gene expression from *monocytes, monocyte-derived dendritic
cells (moDCs) and tolerogenic dendritic cells (tolDCs)* of 33 volunteers
(10 controls and 23 patients; 99 samples), together with lessons that
reproduce, step by step, the figures of the original article, [*Gene
expression profiling of dendritic cell tolerance dysfunction in women
with systemic lupus
erythematosus*](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1771959/full)
(Hernández-Ledesma, Coss-Navarrete *et al.*, 2026, *Front. Immunol.*).

- **Educational use:** a teaching resource in bioinformatics, immunology
  and biomedical sciences.
- **Reproducible analyses:** data, checkpoints and scripts (`data-raw/`)
  to replicate the figures and analyses of the study.
- **Open science:** makes biomedical data generated in Latin America
  visible and reusable.

<img src="man/figures/overview_promo_en.png" alt="GeneExprLupusMx overview: data, workflow, key findings and lessons" width="100%"/>

## ¿Qué está en español y qué en inglés? / What is in Spanish and what is in English?

- **En español e inglés / In Spanish and English:** el README, el sitio
  web, todas las lecciones, la viñeta de introducción, las imágenes de
  resumen de cada lección y el registro de cambios / the README, the
  website, all lessons, the introduction vignette, the summary images of
  each lesson and the changelog.
- **Solo en inglés / English only:** los nombres de las funciones y de
  sus argumentos, y la ayuda de R (por ejemplo,
  `?create_expression_heatmap`); elegimos el inglés para que el paquete
  sea compatible con el resto del ecosistema de R y porque los nombres
  quedan más cortos que en español / function and argument names, and
  the R help pages (e.g. `?create_expression_heatmap`); we chose English
  for compatibility with the rest of the R ecosystem and because the
  names are shorter than in Spanish.

## Instalación / Installation

``` r
# install.packages("pak")
pak::pak("EveliaCoss/GeneExprLupusMx")
```

Para seguir todas las lecciones, instala también los paquetes sugeridos
(algunos son de Bioconductor; `pak` también los instala) / To follow all
the lessons, also install the suggested packages (some are from
Bioconductor; `pak` installs them too):

``` r
pak::pak("EveliaCoss/GeneExprLupusMx", dependencies = TRUE)
```

## Lecciones / Lessons

| Español | English |
|----|----|
| [Primeros pasos con el paquete GeneExprLupusMx](articles/intro_es.html) | [Get started with GeneExprLupusMx](articles/intro_en.html) |
| [1. Conociendo a las participantes](articles/clinical_es.html) | [1. Meeting the participants](articles/clinical_en.html) |
| [2. De las cuentas de RNA-seq a la exploración de datos](articles/intro_RNAseq_es.html) | [2. From RNA-seq counts to data exploration](articles/intro_RNAseq_en.html) |
| [3. Genes diferencialmente expresados entre pacientes y controles](articles/l3_DEGs_es.html) | [3. Differentially expressed genes between patients and controls](articles/l3_DEGs_en.html) |
| [4. Funciones biológicas de los genes diferencialmente expresados](articles/l4_GOterms_es.html) | [4. Biological functions of differentially expressed genes](articles/l4_GOterms_en.html) |
| [5. Diferenciación de monocitos a células dendríticas](articles/l5_DEGs_monocytes_diff_es.html) | [5. Differentiation of monocytes into dendritic cells](articles/l5_DEGs_monocytes_diff_en.html) |
| [6. La firma transcripcional de las células dendríticas tolerogénicas](articles/l6_DEGs_tolDcs_es.html) | [6. The transcriptional signature of tolerogenic dendritic cells](articles/l6_DEGs_tolDcs_en.html) |
| [7. ¿Se diferencian igual las células de pacientes y controles?](articles/l7_DEGs_between_groups_es.html) | [7. Do patient and control cells differentiate in the same way?](articles/l7_DEGs_between_groups_en.html) |
| [Cómo usar las funciones del paquete](articles/functions_es.html) | [How to use the package functions](articles/functions_en.html) |
| [Descarga de datos](articles/download_es.html) | [Data download](articles/download_en.html) |
| [Registro de cambios](articles/news_es.html) | [Changelog](news/index.html) |

## Datos / Data

``` r
library(GeneExprLupusMx)
filtered_txi <- download_data("filtered_txi") # descarga la primera vez, luego lee la copia / downloads the first time, then reads the copy
dim(filtered_txi$counts) # genes x muestras / genes x samples
#> [1] 21718    99
table(metadata_cleaned$Group, metadata_cleaned$Cell_type)
#>       
#>        moDC monocyte tolDC
#>   Ctrl   10       10    10
#>   SLE    23       23    23
```

`filtered_txi` tiene las cuentas por gen (Salmon + `tximport`) sin genes
repetidos; no está filtrado por expresión, eso se hace en la lección 2.
`metadata_cleaned` tiene los metadatos de cada muestra, revisados y con
formato uniforme. **/** `filtered_txi` holds the gene counts (Salmon +
`tximport`) without repeated genes; it is not filtered by expression,
which is done in lesson 2. `metadata_cleaned` holds the metadata of each
sample, checked and with a uniform format.

Los datos crudos de secuenciación (FASTQ) están en el [European
Genome-phenome Archive (EGA)](https://ega-archive.org/) con acceso
controlado; los identificadores se encuentran en la Tabla suplementaria
2 del artículo. **/** The raw sequencing data (FASTQ) are deposited in
the [European Genome-phenome Archive (EGA)](https://ega-archive.org/)
under controlled access; the identifiers are listed in Supplementary
Table 2 of the article.

## Origen de los datos / Data sources

Los datos y el código en los que se basa este paquete provienen del
[artículo
original](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1771959/full)
y del análisis depositado en
[Zenodo](https://doi.org/10.5281/zenodo.17742206); por favor, cita ambas
fuentes (ver “Cómo citar los datos”). Aquí se reorganizaron en objetos
de R listos para usar; los scripts de `data-raw/` documentan cada paso.
**/** The data and code on which this package is based come from the
[original
article](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1771959/full)
and the analysis deposited in
[Zenodo](https://doi.org/10.5281/zenodo.17742206); please cite both
sources (see “How to cite the data”). Here they were reorganized into
ready-to-use R objects; the `data-raw/` scripts document each step.

## Cómo citar / How to cite

Hay dos citas: una para el **paquete** y otra para los **datos**; si
usas este recurso, por favor incluye ambas. **/** There are two
citations: one for the **package** and one for the **data**; if you use
this resource, please include both.

**1) Cómo citar el paquete / How to cite the package**

> Coss E (2026) *GeneExprLupusMx: Lupus RNA-Seq Data from Mexican Women
> with Bilingual Lessons*. Paquete de R.
> <https://github.com/EveliaCoss/GeneExprLupusMx> [doi:
> 10.5281/zenodo.23751369](https://doi.org/10.5281/zenodo.23751369).

Este DOI siempre apunta a la versión más reciente; en
[Zenodo](https://doi.org/10.5281/zenodo.23751369) encontrarás el DOI de
cada versión. **/** This DOI always points to the latest version; on
[Zenodo](https://doi.org/10.5281/zenodo.23751369) you can find the DOI
of each version.

**2) Cómo citar los datos / How to cite the data**

> Hernández-Ledesma AL, Coss-Navarrete EL, *et al* (2026) [Gene
> expression profiling of dendritic cell tolerance dysfunction in women
> with systemic lupus
> erythematosus](https://www.frontiersin.org/journals/immunology/articles/10.3389/fimmu.2026.1771959/full).
> *Front. Immunol.* 17:1771959. [doi:
> 10.3389/fimmu.2026.1771959](https://doi.org/10.3389/fimmu.2026.1771959).

> Coss-Navarrete EL, Hernández-Ledesma AL, *et al* (2025) [Analysis of
> gene expression profiles during tolerance induction in dendritic cells
> from women with Systemic Lupus
> Erythematosus](https://doi.org/10.5281/zenodo.17742206) \[Data set\].
> *Zenodo*. [doi:
> 10.5281/zenodo.17742206](https://doi.org/10.5281/zenodo.17742206).

## Agradecimientos / Acknowledgements

**Inspiración.** Este paquete se inspira en
[palmerpenguins](https://allisonhorst.github.io/palmerpenguins/)
(Allison Horst, Alison Hill y Kristen Gorman), que mostró cómo un
paquete de datos abiertos puede convertirse en un recurso educativo para
aprender R, y en [karel](https://docs.ropensci.org/karel/) (Marcos
Prunello), que demuestra el valor de una documentación bilingüe, en
español e inglés, para acercar la programación a más personas. **/**
This package is inspired by
[palmerpenguins](https://allisonhorst.github.io/palmerpenguins/)
(Allison Horst, Alison Hill and Kristen Gorman), which showed how an
open data package can become an educational resource for learning R, and
by [karel](https://docs.ropensci.org/karel/) (Marcos Prunello), which
demonstrates the value of bilingual documentation, in Spanish and
English, to bring programming to more people.

**rOpenSci.** Agradezco a [rOpenSci](https://ropensci.org/) por
seleccionarme como campeona de su [programa
Champions](https://ropensci.org/champions/) y por acompañarme en la
creación de herramientas abiertas, interactivas y bilingües como esta,
pensadas para compartirse con todo el mundo. **/** I thank
[rOpenSci](https://ropensci.org/) for selecting me as a champion of its
[Champions Program](https://ropensci.org/champions/) and for supporting
me in creating open, interactive and bilingual tools like this one,
meant to be shared with the world.

**Software libre.** Gracias a las autoras, autores y comunidades que
desarrollan y mantienen los paquetes de libre uso que hacen posibles las
lecciones. **/** Thanks to the authors and communities who develop and
maintain the free and open-source packages that make the lessons
possible:

- **Bioconductor:** [DESeq2](https://bioconductor.org/packages/DESeq2),
  [tximport](https://bioconductor.org/packages/tximport),
  [SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment),
  [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap),
  [rrvgo](https://bioconductor.org/packages/rrvgo) y / and
  [org.Hs.eg.db](https://bioconductor.org/packages/org.Hs.eg.db).
- **Análisis y visualización / Analysis and visualization:**
  [dplyr](https://CRAN.R-project.org/package=dplyr),
  [ggplot2](https://CRAN.R-project.org/package=ggplot2),
  [tidyr](https://CRAN.R-project.org/package=tidyr),
  [tibble](https://CRAN.R-project.org/package=tibble),
  [purrr](https://CRAN.R-project.org/package=purrr),
  [stringr](https://CRAN.R-project.org/package=stringr),
  [gprofiler2](https://CRAN.R-project.org/package=gprofiler2),
  [circlize](https://CRAN.R-project.org/package=circlize),
  [cowplot](https://CRAN.R-project.org/package=cowplot),
  [ggrepel](https://CRAN.R-project.org/package=ggrepel),
  [ggh4x](https://CRAN.R-project.org/package=ggh4x),
  [scales](https://CRAN.R-project.org/package=scales),
  [readxl](https://CRAN.R-project.org/package=readxl) y / and
  [stringi](https://CRAN.R-project.org/package=stringi).
- **Desarrollo y documentación / Development and documentation:**
  [knitr](https://CRAN.R-project.org/package=knitr),
  [rmarkdown](https://CRAN.R-project.org/package=rmarkdown),
  [pkgdown](https://CRAN.R-project.org/package=pkgdown),
  [roxygen2](https://CRAN.R-project.org/package=roxygen2),
  [usethis](https://CRAN.R-project.org/package=usethis),
  [testthat](https://CRAN.R-project.org/package=testthat),
  [pak](https://CRAN.R-project.org/package=pak) y / and
  [BiocManager](https://CRAN.R-project.org/package=BiocManager).

También agradecemos a los recursos abiertos
[g:Profiler](https://biit.cs.ut.ee/gprofiler/), [Gene
Ontology](https://geneontology.org/) y
[Reactome](https://reactome.org/), y a las voluntarias que participaron
en el estudio. **/** We also thank the open resources
[g:Profiler](https://biit.cs.ut.ee/gprofiler/), [Gene
Ontology](https://geneontology.org/) and
[Reactome](https://reactome.org/), and the volunteers who took part in
the study.

## Licencia / License

El código del paquete se distribuye bajo la [licencia
MIT](LICENSE.html). Los datos originales provienen de las fuentes
indicadas en *Origen de los datos* (el registro de Zenodo usa la
licencia [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)); si
los usas, cita el artículo y el registro de Zenodo. **/** The package
code is released under the [MIT license](LICENSE.html). The original
data come from the sources listed in *Data sources* (the Zenodo record
uses the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)
license); if you use them, please cite the article and the Zenodo
record.
