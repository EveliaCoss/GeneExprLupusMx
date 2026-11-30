# Ajustes de metadata_cleaned (una fila por muestra) para que coincida con
# volunteer_info (una fila por voluntaria).
# Ejecutar desde la raíz del paquete, después de data-raw/volunteer_info.R:
# source("data-raw/metadata_cleaned.R")

load("data/metadata_cleaned.rda")
load("data/volunteer_info.rda")

# 1. Edad: la de volunteer_info, en las tres muestras de cada voluntaria
volunteer <- sub("_.*", "", as.character(metadata_cleaned$sample_ID))
age <- volunteer_info$Age_years[match(volunteer, volunteer_info$Volunteer_ID)]
metadata_cleaned$Age <- factor(age, levels = sort(unique(age)))

# 2. Actividad de la enfermedad: SLEDAI_category es Zero (puntaje 0),
#    No_activity (1 a 5) o Activity (6 o más), como volunteer_info$SLEDAI.
#    Los controles son Zero. QR021 no tiene puntaje registrado (NA); según
#    volunteer_info no tiene actividad o es baja (No_activity).
qr021 <- volunteer == "QR021"
metadata_cleaned$Sledai_score[qr021] <- NA
metadata_cleaned$Sledai_group[qr021] <- NA
score <- as.numeric(as.character(metadata_cleaned$Sledai_score))
category <- ifelse(metadata_cleaned$Group == "Ctrl" | score %in% 0, "Zero",
                   ifelse(score >= 6, "Activity", "No_activity"))
category[qr021] <- "No_activity"
metadata_cleaned$SLEDAI_category <- factor(category, levels = levels(metadata_cleaned$SLEDAI_category))

# Verificaciones
active <- tapply(metadata_cleaned$SLEDAI_category == "Activity", volunteer, any)
stopifnot(
  sum(active) == 10,
  all(active == (volunteer_info$SLEDAI[match(names(active), volunteer_info$Volunteer_ID)] %in% 1)),
  !anyNA(metadata_cleaned$Age),
  all(ifelse(age < 30, "less30", "more30") == metadata_cleaned$Group_age)
)

usethis::use_data(metadata_cleaned, overwrite = TRUE, compress = "xz")
