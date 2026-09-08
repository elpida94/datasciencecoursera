library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(openxlsx)

# ---- CONFIG ------------------------------------------------------------------
input_file  <- "2026_08_27_SLs extract vs 0p1PBS_HEL vs VCR -.xlsx"
sheet_name  <- "2026_08_27_SLs extract vs 0p1PB"
output_file <- "sphingolipid_analysis_R.xlsx"

IS_PMOL <- 5

dens_order <- c("10K", "25K", "50K", "100K", "250K", "500K", "1M")
dens_map   <- c("10k" = 10000, "25k" = 25000, "50k" = 50000, "100k" = 100000,
                "250k" = 250000, "500k" = 500000, "1m" = 1000000)
dens_label <- c(`10000` = "10K", `25000` = "25K", `50000` = "50K", `100000` = "100K",
                `250000` = "250K", `500000` = "500K", `1000000` = "1M")

if (!file.exists(input_file)) {
  stop("Input file not found: ", normalizePath(input_file, mustWork = FALSE))
}

# ---- 1. READ RAW DATA ---------------------------------------------------------
raw <- read_excel(input_file, sheet = sheet_name)

# ---- 2. PARSE INJECTION NAME --------------------------------------------------
parse_injection <- function(name) {
  n       <- str_remove(name, "^2026_08_27_")
  is_dh   <- str_detect(n, "_dh$")
  n       <- str_remove(n, "_dh$")
  is_x100 <- str_detect(n, "x100dil")
  n       <- str_remove(n, "x100dil__")

  dens_str <- str_extract(n, "^\\d+[kKmM]?")
  dens_key <- tolower(dens_str)
  density  <- unname(dens_map[dens_key])
  rest     <- if (!is.na(dens_str)) str_remove(n, paste0("^", dens_str, "_")) else n
  cell_line <- if (str_starts(rest, "HEL")) "HEL" else "VCR"
  matrix    <- if (str_detect(rest, "PBS")) "PBS" else "Extract"
  channel   <- if (is_x100) "x100dil" else if (is_dh) "dh" else "base"

  tibble(CellLine = cell_line, Density = density, Matrix = matrix, Channel = channel)
}

parsed_cols <- map_dfr(raw$`Injection Name`, parse_injection)
df <- bind_cols(raw, parsed_cols)
df$DensityLabel <- factor(dens_label[as.character(df$Density)], levels = dens_order)

# ---- 3. CLASSIFY COMPOUNDS ----------------------------------------------------
classify <- function(name, ctype) {
  if (ctype == "Internal Standard")                          return("Internal Standard")
  if (str_starts(name, "Cer d18:1/"))                        return("Ceramide (Cer d18:1)")
  if (str_starts(name, "Cer d18:0/"))                        return("Dihydroceramide (Cer d18:0)")
  if (str_detect(name, "Cer d20:1 \\(-OH\\)"))               return("Hydroxy-Ceramide (Cer d20:1-OH)")
  if (str_starts(name, "HexCer"))                            return("Hexosylceramide (HexCer)")
  if (str_starts(name, "Hex2Cer"))                           return("Dihexosylceramide (Hex2Cer)")
  if (str_starts(name, "Hex3Cer"))                           return("Trihexosylceramide (Hex3Cer)")
  if (str_starts(name, "CerP"))                              return("Ceramide-1-phosphate (CerP)")
  if (str_detect(name, "SM") && !str_detect(name, "Lyso"))   return("Sphingomyelin (SM)")
  if (str_detect(name, "Lyso SM"))                           return("Lyso-SM")
  if (str_detect(name, "Sphinganine"))                       return("Free sphingoid base (Sphinganine)")
  if (str_detect(name, "Sphingosine"))                       return("Free sphingoid base (Sphingosine)")
  if (str_detect(name, "dhS1P"))                             return("Dihydro-S1P")
  if (str_detect(name, "S1P"))                               return("S1P")
  if (str_detect(name, "lyso-Gb3"))                          return("Lyso-Gb3")
  if (str_detect(name, "GlcCer-Sph"))                        return("GlcCer-Sph")
  "Other"
}

df$Class <- map2_chr(df$`Compound Name`, df$`Compound Type`, classify)

# ---- 4. DETERMINE PRIMARY QUANT CHANNEL PER COMPOUND --------------------------
channel_counts <- df %>%
  group_by(`Compound Name`, Channel) %>%
  summarise(n_detected = sum(!is.na(Response)), n_rows = n(), .groups = "drop")

primary_channel <- channel_counts %>%
  group_by(`Compound Name`) %>%
  summarise(
    QuantChannel = if (sum(n_detected) > 0) Channel[which.max(n_detected)]
    else Channel[which.max(n_rows)],
    .groups = "drop"
  )

df   <- df %>% left_join(primary_channel, by = "Compound Name")
tidy <- df %>% filter(Channel == QuantChannel)

# ---- 5. ANALYTE-LEVEL TABLE ---------------------------------------------------
analytes <- tidy %>%
  filter(`Compound Type` == "Analyte") %>%
  mutate(
    Detected             = !is.na(Response),
    Est_pmol_in_sample   = if_else(Detected, `Response Ratio` * IS_PMOL, NA_real_),
    Est_pmol_per_1e6cells = Est_pmol_in_sample / (Density / 1e6),
    SampleCol            = paste(CellLine, Matrix, DensityLabel, sep = " | ")
  )

col_order <- expand.grid(dens = dens_order, mx = c("PBS", "Extract"), cl = c("HEL", "VCR"),
                         stringsAsFactors = FALSE) %>%
  mutate(col = paste(cl, mx, dens, sep = " | ")) %>%
  pull(col)

ensure_cols <- function(tbl, cols, fill = NA) {
  missing <- setdiff(cols, names(tbl))
  if (length(missing) > 0) {
    for (m in missing) tbl[[m]] <- fill
  }
  tbl
}

# ---- 6. DETECTION MATRIX ------------------------------------------------------
detect_matrix <- analytes %>%
  select(Class, `Compound Name`, SampleCol, Detected) %>%
  pivot_wider(names_from = SampleCol, values_from = Detected) %>%
  ensure_cols(col_order, fill = FALSE) %>%
  select(Class, `Compound Name`, all_of(col_order)) %>%
  arrange(Class, `Compound Name`) %>%
  as.data.frame()

# ---- 7. CLASS DETECTION SUMMARY -----------------------------------------------
class_summary <- analytes %>%
  group_by(Class, SampleCol) %>%
  summarise(pct_detected = 100 * mean(Detected), .groups = "drop") %>%
  pivot_wider(names_from = SampleCol, values_from = pct_detected) %>%
  ensure_cols(col_order, fill = NA_real_) %>%
  select(Class, all_of(col_order)) %>%
  arrange(Class)

# ---- 8. QUANTIFIED DATA -------------------------------------------------------
quant_data <- analytes %>%
  select(CellLine, Matrix, DensityLabel, Class, `Compound Name`, QuantChannel,
         Response, `IS Response`, `Response Ratio`, `Signal to Noise`, Detected,
         Est_pmol_in_sample, Est_pmol_per_1e6cells) %>%
  arrange(Class, `Compound Name`, CellLine, Matrix, DensityLabel)

# ---- 9. INTERNAL STANDARD RESPONSE CONSISTENCY --------------------------------
is_summary_long <- analytes %>%
  group_by(`Linked IS`, CellLine, Matrix, DensityLabel) %>%
  summarise(IS_Response = mean(`IS Response`, na.rm = TRUE), .groups = "drop")

is_summary_wide <- is_summary_long %>%
  pivot_wider(names_from = DensityLabel, values_from = IS_Response) %>%
  ensure_cols(dens_order, fill = NA_real_) %>%
  select(`Linked IS`, CellLine, Matrix, all_of(dens_order))

is_cv <- is_summary_wide %>%
  rowwise() %>%
  mutate(
    CV_pct = round(100 * sd(c_across(all_of(dens_order)), na.rm = TRUE) /
                     mean(c_across(all_of(dens_order)), na.rm = TRUE), 1)
  ) %>%
  ungroup()

# ---- 10. WRITE FORMATTED EXCEL WORKBOOK ---------------------------------------
wb <- createWorkbook()
hdr_style <- createStyle(fontName = "Arial", fontColour = "#FFFFFF", fgFill = "#1F4E78",
                         halign = "center", valign = "center", textDecoration = "bold",
                         wrapText = TRUE, border = "TopBottomLeftRight")
green_style <- createStyle(fgFill = "#C6EFCE")
red_style <- createStyle(fgFill = "#FFC7CE")
yellow_style <- createStyle(fgFill = "#FFEB9C")

addWorksheet(wb, "Detection Matrix")
writeData(wb, "Detection Matrix", detect_matrix, headerStyle = hdr_style)
freezePane(wb, "Detection Matrix", firstActiveRow = 2, firstActiveCol = 3)
n_row <- nrow(detect_matrix) + 1
n_col <- ncol(detect_matrix)
for (r in 2:n_row) {
  for (c in 3:n_col) {
    val <- detect_matrix[r - 1, c][[1]]
    addStyle(wb, "Detection Matrix", style = if (isTRUE(val)) green_style else red_style,
             rows = r, cols = c, gridExpand = FALSE, stack = TRUE)
  }
}
setColWidths(wb, "Detection Matrix", cols = 1, widths = 30)
setColWidths(wb, "Detection Matrix", cols = 2, widths = 24)
setColWidths(wb, "Detection Matrix", cols = 3:n_col, widths = 9)

addWorksheet(wb, "Class Detection Summary")
writeData(wb, "Class Detection Summary", class_summary, headerStyle = hdr_style)
conditionalFormatting(wb, "Class Detection Summary",
                      cols = 2:ncol(class_summary), rows = 2:(nrow(class_summary) + 1),
                      type = "colourScale",
                      style = c("#FFC7CE", "#FFEB9C", "#C6EFCE"))
setColWidths(wb, "Class Detection Summary", cols = 1, widths = 34)
setColWidths(wb, "Class Detection Summary", cols = 2:ncol(class_summary), widths = 9)

addWorksheet(wb, "Quantified Data")
writeData(wb, "Quantified Data", quant_data, headerStyle = hdr_style)
freezePane(wb, "Quantified Data", firstActiveRow = 2)
setColWidths(wb, "Quantified Data", cols = 1:ncol(quant_data), widths = "auto")

addWorksheet(wb, "IS Response Summary")
writeData(wb, "IS Response Summary", is_cv, headerStyle = hdr_style)
cv_col_idx <- ncol(is_cv)
flag_rows <- which(is_cv$CV_pct > 25) + 1
if (length(flag_rows) > 0) {
  addStyle(wb, "IS Response Summary", style = yellow_style,
           rows = flag_rows, cols = cv_col_idx, gridExpand = TRUE, stack = TRUE)
}
setColWidths(wb, "IS Response Summary", cols = 1, widths = 24)
setColWidths(wb, "IS Response Summary", cols = 2:ncol(is_cv), widths = 11)

notes <- tibble::tribble(
  ~Topic, ~Note,
  "Scope", "Injection-level LC-MS/MS sphingolipid data for HEL and VCR cell pellets diluted to 7 target cell numbers (10K-1M), in PBS and organic extraction solvent matrices.",
  "Detected", "A compound is scored 'Detected' if a peak was integrated (Response is not blank) in its assigned quant channel. No Signal:Noise cutoff is applied -- some 'Detected' calls may be low-confidence, near-background peaks.",
  "Quant Channel", "Each compound is analyzed in exactly one of three injection channels: 'base' (neat), 'dh' (dihydro-ceramide/CerP/Hex3Cer/sphingoid-base method), or 'x100dil' (100x diluted, used for sphingomyelins). The channel actually holding non-blank data for each compound was auto-detected and used consistently.",
  "Est. pmol calculation", "Est. pmol in sample = Response Ratio x 5 pmol IS spiked per sample. Assumes a 1:1 analyte:IS response factor (not calibration-curve-verified) -- treat as semi-quantitative, for trend comparison only.",
  "Est. pmol / 1e6 cells", "Est. pmol in sample divided by (cell number / 1,000,000), normalizing to a common cell-number basis.",
  "IS Response", "Taken from the same row/injection as each analyte, so it is already channel-matched. CV% is the coefficient of variation of that IS across the 7 densities -- a high CV flags a density-dependent matrix effect.",
  "Not evaluated here", "Denominator (protein/DNA) reliability limits were established separately from the DC/PicoGreen assay results -- not recomputed in this script."
)

addWorksheet(wb, "Notes & Assumptions")
writeData(wb, "Notes & Assumptions", notes, headerStyle = hdr_style)
addStyle(wb, "Notes & Assumptions", style = createStyle(fontName = "Arial", fontSize = 10, wrapText = TRUE, valign = "top"),
         rows = 2:(nrow(notes) + 1), cols = 2, gridExpand = TRUE, stack = TRUE)
setColWidths(wb, "Notes & Assumptions", cols = 1, widths = 22)
setColWidths(wb, "Notes & Assumptions", cols = 2, widths = 110)

saveWorkbook(wb, output_file, overwrite = TRUE)
cat("Saved:", normalizePath(output_file, mustWork = FALSE), "\n")
