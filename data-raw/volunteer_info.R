# Información clínica por voluntaria (una fila por persona).
# Fuente: Table S1 del material suplementario del artículo (archivo
# "Table 1.xlsx"): "Clinical and sociodemographic information per volunteer used
# for normality assessment and descriptive analyses". Transcrita en
# data-raw/volunteer_info.csv con los mismos nombres de columna; GCC_drug y
# GCC_dose_mg se derivan de Treatment_GCC (por ejemplo, "PDN 5 mg").
# Ejecutar desde la raíz del paquete: source("data-raw/volunteer_info.R")

raw <- read.csv("data-raw/volunteer_info.csv", na.strings = c("", "NA"))
load("data/metadata_cleaned.rda")
is_sle <- raw$Group == "SLE"

# En pacientes, una celda vacía de tratamiento = no lo recibe (FALSE), salvo si
# todas sus celdas de tratamiento están vacías: entonces no se registró (NA).
# En controles no aplica (NA).
treatment_cols <- c("Treatment_GCC", "Treatment_AM", "Treatment_MMF", "Treatment_AZT", "Treatment_MTT")
not_recorded <- is_sle & rowSums(!is.na(raw[treatment_cols])) == 0
took <- function(x) ifelse(is_sle & !not_recorded, !is.na(x), NA)

# Meses en inglés con month.name para no depender del idioma del sistema
month <- match(sub(" .*", "", raw$Time_of_recruitment), month.name)
year  <- sub(".* ", "", raw$Time_of_recruitment)

volunteer_info <- data.frame(
  Volunteer_ID           = raw$Volunteer_ID,
  Volunteer              = raw$Volunteer,
  Group                  = factor(raw$Group, levels = c("Ctrl", "SLE")),
  Age_years              = raw$Age_years,
  Years_with_diagnosis   = raw$Years_with_diagnosis,
  Age_at_diagnosis_years = raw$Age_at_diagnosis_years,
  SLEDAI                 = raw$SLEDAI,
  Nephritis              = factor(raw$Nephritis, levels = c("No", "Yes")),
  Treatment_GCC          = took(raw$Treatment_GCC),
  GCC_drug               = sub("^(PD[NS]).*", "\\1", raw$Treatment_GCC),
  GCC_dose_mg            = as.numeric(ifelse(grepl("[0-9]", raw$Treatment_GCC),
                                             gsub("[^0-9.]", "", raw$Treatment_GCC), NA)),
  Treatment_AM           = took(raw$Treatment_AM),
  Treatment_MMF          = took(raw$Treatment_MMF),
  Treatment_AZT          = took(raw$Treatment_AZT),
  Treatment_MTT          = took(raw$Treatment_MTT),
  Time_of_recruitment    = as.Date(sprintf("%s-%02d-01", year, month))
)

# Los glucocorticoides y su dosis se toman de metadata_cleaned (GC y Dose), para
# que las dos tablas coincidan.
meta <- metadata_cleaned[match(volunteer_info$Volunteer_ID,
                               sub("_.*", "", metadata_cleaned$sample_ID)), ]
sle <- volunteer_info$Group == "SLE"
dose <- as.numeric(as.character(meta$Dose))
volunteer_info$Treatment_GCC[sle] <- as.character(meta$GC[sle]) == "Si"
volunteer_info$GCC_dose_mg[sle]   <- ifelse(dose[sle] > 0, dose[sle], NA)
volunteer_info$GCC_drug[sle & !volunteer_info$Treatment_GCC] <- NA

volunteer_info <- volunteer_info[order(volunteer_info$Volunteer), ]
rownames(volunteer_info) <- NULL

# Verificaciones
stopifnot(
  nrow(volunteer_info) == 33,
  !anyDuplicated(volunteer_info$Volunteer_ID),
  !anyNA(volunteer_info$Time_of_recruitment),
  setequal(volunteer_info$Volunteer_ID, sub("_.*", "", metadata_cleaned$sample_ID)),
  with(subset(volunteer_info, Treatment_GCC), !anyNA(GCC_drug) & !anyNA(GCC_dose_mg)),
  with(subset(volunteer_info, Group == "SLE"),
       all(Age_years - Years_with_diagnosis == Age_at_diagnosis_years))
)

usethis::use_data(volunteer_info, overwrite = TRUE, compress = "xz")
