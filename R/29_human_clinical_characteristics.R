# =========================================================
# 29. Characteristics of the human participants (Supplemental Table S14)
#
# The participants are those of the bulk RNA sequencing of Hahn et al. 2021 whose right ventricular septum
# samples are used here: HFpEF, HFrEF and nonfailing donors. The left septal samples used in one comparison
# match them on age, sex, race, body mass index, diagnosis and ejection fraction and are treated as the same
# participants. Every value comes from the clinical table deposited with the dataset (Zenodo record 4287234).
#
# Values are the median (25th to 75th percentile) or the number (percentage). "n = ..." marks a value that is
# recorded for only part of a group, and "-" a value that is not recorded for the group at all.
#
# RUN (from the repository root):  Rscript R/29_human_clinical_characteristics.R
# WRITES results/human_clinical_characteristics.csv
# =========================================================

# the download helpers are defined at the top of R/11, up to the line that reads the MGI table
lines <- readLines("R/11_generality_across_models.R")
eval(parse(text = paste(lines[1:(grep("^mgi <- ", lines)[1] - 1)], collapse = "\n")), envir = globalenv())
library(readxl)

# one row per participant: the right septal samples that are in the count table
clinical <- read.csv(hahn2021_clinical(), fileEncoding = "UTF-8-BOM", check.names = FALSE,
                     stringsAsFactors = FALSE, na.strings = c("", "NA"))
counts_file <- file.path(hahn2021_folder(), "RawReads_RVS_Ensembl_geneName.xlsx")
sequenced <- colnames(read_excel(counts_file, n_max = 0))[-1]
people <- clinical[clinical$`Tissue Abbr` == "RVS" & as.character(clinical$SequenceRunId) %in% sequenced, ]
people$Sex <- ifelse(tolower(people$Sex) == "female", "Female", "Male")   # the file has one "male" in lower case

groups <- c(Nonfailing = "Normal", HFpEF = "HFpEF", HFrEF = "HFrEF")

# median (25th to 75th percentile) of a numeric column in one group
median_text <- function(values, digits) {
  recorded <- values[!is.na(values)]
  if (length(recorded) == 0) return("-")
  q <- quantile(recorded, c(0.5, 0.25, 0.75))
  number <- paste0("%.", digits, "f")
  text <- sprintf(paste0(number, " (", number, " to ", number, ")"), q[1], q[2], q[3])
  if (length(recorded) < length(values)) text <- paste0(text, ", n = ", length(recorded))
  text
}

# number (percentage) of participants of one group with a given entry
count_text <- function(values, wanted) {
  recorded <- values[!is.na(values)]
  if (length(recorded) == 0) return("-")
  text <- sprintf("%d (%.0f%%)", sum(recorded %in% wanted), 100 * mean(recorded %in% wanted))
  if (length(recorded) < length(values)) text <- paste0(text, ", n = ", length(recorded))
  text
}

one_row <- function(label, summarise) {
  row <- data.frame(characteristic = label)
  for (name in names(groups)) row[[name]] <- summarise(people[people$`Disease Abbr` == groups[[name]], ])
  row
}
numeric_row <- function(label, column, digits = 0) one_row(label, function(g) median_text(g[[column]], digits))
count_row <- function(label, column, wanted = "Yes") one_row(label, function(g) count_text(g[[column]], wanted))

table_s14 <- rbind(
  one_row("Participants, n", function(g) as.character(nrow(g))),
  numeric_row("Age, years", "Age"),
  one_row("Age range, years", function(g) paste(range(g$Age), collapse = " to ")),
  count_row("Female sex", "Sex", "Female"),
  count_row("Race or ethnicity: Black", "Race", "Black"),
  count_row("Race or ethnicity: White", "Race", "White"),
  count_row("Race or ethnicity: Hispanic or Latino", "Race", "Hispanic or Latino"),
  count_row("Race or ethnicity: other", "Race", "Other"),
  numeric_row("Body mass index, kg/m2", "BMI, kg/m2", 1),
  numeric_row("Left ventricular ejection fraction, %", "LVEF, %"),
  numeric_row("Left ventricular mass index, g/m2", "LVMI, g/m2"),
  numeric_row("Estimated glomerular filtration rate, mL/min/1.73 m2", "eGFR, mL/min/1.73m2"),
  numeric_row("Systolic blood pressure, mmHg", "SBP, mmHg"),
  numeric_row("Diastolic blood pressure, mmHg", "DBP, mmHg"),
  numeric_row("NT-proBNP, pg/mL", "NTproBNP, pg/mL"),
  numeric_row("Pulmonary artery wedge pressure, mmHg", "PAWP, mmHg"),
  count_row("Hypertension", "Hypertension"),
  count_row("Diabetes", "Diabetes"),
  count_row("Coronary artery disease", "CAD"),
  count_row("Atrial fibrillation or flutter", "AFib/Flutter"),
  count_row("ACE inhibitor or angiotensin receptor blocker", "ACEi/ARB"),
  count_row("Beta blocker", "Beta Blocker"),
  count_row("Loop diuretic", "Loop Diuretic"),
  count_row("NYHA class III or IV", "NYHA Class", c("III", "IV")),
  count_row("Heart failure hospitalization in the previous 12 months", "HF Hospitalization prior 12mos"),
  count_row("Biopsy: moderate or severe fibrosis", "Myocardial Fibrosis", c("Moderate", "Severe")),
  count_row("Biopsy: moderate or severe myocyte hypertrophy", "Myocyte Hypertrophy", c("Moderate", "Severe")),
  count_row("HFrEF cause: nonischemic dilated cardiomyopathy", "HFrEF etiology", "NICM"),
  count_row("HFrEF cause: ischemic heart disease", "HFrEF etiology", "Ischemic"),
  count_row("HFrEF cause: familial cardiomyopathy", "HFrEF etiology", "Familial"),
  count_row("HFrEF cause: left ventricular noncompaction", "HFrEF etiology", "LV non-compaction"),
  count_row("HFrEF cause: sarcoidosis", "HFrEF etiology", "Sarcoidosis"))

dir.create("results", showWarnings = FALSE)
write.csv(table_s14, "results/human_clinical_characteristics.csv", row.names = FALSE)
print(table_s14, right = FALSE, row.names = FALSE)
