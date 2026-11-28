# =============================================================================
# Biba-MASH | Figure 8 integrated 6-panel review (docking-dominant)
# R 4.4.1 | Windows PowerShell | PDF vector composition ONLY
# A: original RF/LASSO/SVM-RFE plot; B: original STRING network
# C-F: four existing docking pairs, true 2x2 layout (protein + 3D pocket)
# No re-fitting, no docking runs, no STRING queries, no data replacement.
# =============================================================================
local({
  ROOT <- Sys.getenv("BIBA_PROJECT_ROOT", unset=".")
  OUT <- file.path(ROOT, "Fig7_Fig8_SUBMISSION", "01_FIGURES_FINAL")
  dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

  # The reviewed four-panel figure supplies ONLY its original lower C/D plots.
  FIG8 <- file.path(OUT, "Figure8_FINAL_REVIEW.pdf")
  # Use the local final docking PDF with three columns; extract only its first
  # two columns (whole-protein localization and binding pocket), not 2D contacts.
  DOCK <- file.path(OUT, "Figure9_Main_Submission_Candidate.pdf")
  if (!file.exists(DOCK)) {
    DOCK <- file.path(OUT, "Figure9_Main_Submission_Candidate(1).pdf")
  }
  if (!file.exists(FIG8)) stop("Missing Figure 8: ", FIG8)
  if (!file.exists(DOCK)) stop("Missing original docking PDF: ", DOCK)
  stopifnot(pdftools::pdf_info(FIG8)$pages == 1L,
            pdftools::pdf_info(DOCK)$pages == 1L)

  py <- Sys.which("python")
  if (!nzchar(py)) stop("Python is not on PATH")
  probe <- suppressWarnings(system2(py, c("-c", shQuote("import fitz")),
                                    stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(probe, "status")) && attr(probe, "status") != 0L)
    stop("Install PyMuPDF first: python -m pip install pymupdf")

  OUT_PDF <- file.path(OUT, "Figure8_TARGET_DOCKING_6PANEL_REVIEW.pdf")
  OUT_TIF <- file.path(OUT, "Figure8_TARGET_DOCKING_6PANEL_REVIEW_600dpi.tiff")
  OUT_LEG <- file.path(OUT, "Figure8_TARGET_DOCKING_6PANEL_Legend_EN.txt")
  scratch <- tempfile("figure8_6panel_")
  dir.create(scratch)
  pyfile <- file.path(scratch, "compose.py")

  python_code <- r"---(
import sys, os, fitz
fig8, dock, target = sys.argv[1:4]
source = fitz.open(fig8)
struct = fitz.open(dock)
if len(source) != 1 or len(struct) != 1:
    raise ValueError("Expected one-page input PDFs")
if abs(source[0].rect.width - 960) > 2 or abs(source[0].rect.height - 728) > 2:
    raise ValueError("Unexpected Figure 8 dimensions; check source version")
if abs(struct[0].rect.width - 510.2) > 3 or abs(struct[0].rect.height - 652) > 3:
    raise ValueError("Docking PDF is not the audited 4x3 layout (510x652 pt)")

page_w, page_h = 1100, 980
out = fitz.open()
p = out.new_page(width=page_w, height=page_h)
ink, muted, divider = (.18,.27,.33), (.43,.52,.57), (.84,.89,.91)

# Helvetica font aliases are valid PyMuPDF built-in PDF fonts.
# Avoid the invalid alias 'helv-bold'. ASCII titles ensure font portability.
regular, bold = 'helv', 'hebo'

def text(pos, value, size, weight=regular, color=ink):
    p.insert_text(pos, value, fontsize=size, fontname=weight, color=color)

text((25,23), 'TARGET PRIORITIZATION', 10, bold, muted)

# The figure's originally titled C/D are NOT embedded as a whole page.
# Crop only the original plots, and author new A/B titles once.
upper = [
 ('A', 'Multi-algorithm feature selection',
  'RF importance with LASSO and SVM-RFE selections',
  fitz.Rect(30,410,478,715), fitz.Rect(24,63,550,312)),
 ('B', 'STRING functional-association network',
  '16 candidates | 36 retained edges | 17 high-confidence',
  fitz.Rect(496,434,945,719), fitz.Rect(568,63,1075,312))
]
for letter,title,sub,clip,dest in upper:
    text((dest.x0,42), letter+'  '+title, 11.4, bold)
    text((dest.x0,57), sub, 7.3, regular, muted)
    p.show_pdf_page(dest, source, 0, clip=clip, keep_proportion=True)

p.draw_line((25,326),(1075,326),color=divider,width=.7)
text((25,347), 'REPRESENTATIVE MOLECULAR DOCKING', 11, bold)
text((25,364), 'Whole-protein localization and predicted binding-pocket poses of four selected compound-target pairs', 7.5, regular, muted)

# Source row bounds were checked against Figure9_Main_Submission_Candidate.pdf.
# Each row is cropped in two columns and placed in a 2x2 grid.
rows = [(67,191),(208,333),(349,475),(492,620)]
pairs = [
 ('MAPK14', 'Piperine', '8VXE A', '-8.242'),
 ('NR3C1', '9,17-Octadecadienal (Z)', '7PRX A', '-6.574'),
 ('ROCK2', '9,17-Octadecadienal (Z)', '8X92 A', '-5.343'),
 ('ALDH1A1', 'Piperonylic acid', '4WPN A', '-5.913')
]
for i, (gene,compound,pdb,energy) in enumerate(pairs):
    column,row = i % 2, i // 2
    x0, y0 = 25 + column*540, 384 + row*287
    x1, y1 = x0+508, y0+263
    text((x0+5,y0+14), 'CDEF'[i]+'  '+gene+' - '+compound, 9.4, bold)
    energy_label = f'{pdb} | {energy} kcal/mol'
    tw = fitz.get_text_length(energy_label, fontname=regular, fontsize=7.5)
    text((x1-tw-4,y0+28), energy_label, 7.5, regular, muted)
    p.draw_line((x0,y0+36),(x1,y0+36),color=divider,width=.5)
    ya,yb = rows[i]
    clip = fitz.Rect(3,ya,335,yb)
    frame = fitz.Rect(x0+4,y0+42,x1-4,y1-5)
    p.show_pdf_page(frame,struct,0,clip=clip,keep_proportion=True)

p.draw_line((25,957),(1075,957),color=divider,width=.6)
text((25,972), 'Docking poses are computational hypotheses; multiple low-energy poses were reported for NR3C1 and ROCK2.', 6.8, regular, muted)

tmp = target + '.tmp.pdf'
if os.path.exists(tmp): os.remove(tmp)
out.save(tmp, garbage=4, deflate=True)
out.close();source.close();struct.close()
verification = fitz.open(tmp)
if len(verification) != 1:
    raise RuntimeError('Output must have one page')
for gene in ['MAPK14', 'NR3C1', 'ROCK2', 'ALDH1A1']:
    if not verification[0].search_for(gene):
        raise RuntimeError('Missing target label: '+gene)
verification.close()
os.replace(tmp, target)
print('Integrated PDF saved:',target)
)---"

  writeLines(python_code, pyfile, useBytes = TRUE)
  args <- c(pyfile, FIG8, DOCK, OUT_PDF)
  log <- suppressWarnings(system2(py, shQuote(args), stdout = TRUE,
                                   stderr = TRUE))
  rc <- attr(log, "status")
  if ((!is.null(rc) && rc != 0L) || !file.exists(OUT_PDF))
    stop("PDF composition failed:\n", paste(log, collapse = "\n"))

  pdftools::pdf_convert(OUT_PDF, format = "tiff", dpi = 600,
                        filenames = OUT_TIF, verbose = FALSE)
  if (!file.exists(OUT_TIF)) stop("TIFF export failed")

  writeLines(c(
    "Figure 8. Integrated machine-learning/STRING-informed target prioritization and representative molecular docking.",
    "(A) Source-frozen Random Forest importance across 16 historical candidates with LASSO and SVM-RFE membership; four final targets are highlighted. The methods do not uniquely identify the author-locked four targets.",
    "(B) Original 16-node STRING functional association graph with 36 saved edges at score >= 400; 17 saved high-confidence edges (score >= 700) are emphasized. STRING links do not prove direct binding.",
    "(C) MAPK14-Piperine, 8VXE A, -8.242 kcal/mol.",
    "(D) NR3C1-9,17-Octadecadienal (Z), 7PRX A, -6.574 kcal/mol.",
    "(E) ROCK2-9,17-Octadecadienal (Z), 8X92 A, -5.343 kcal/mol.",
    "(F) ALDH1A1-Piperonylic acid, 4WPN A, -5.913 kcal/mol.",
    "Docking poses are structural hypotheses, not evidence of target-dependent drug efficacy. Multiple low-energy poses were noted for NR3C1 and ROCK2; no unique binding mode is inferred.",
    "The original LASSO coefficient path, CV curve, ROC and full 2D docking contacts remain available as supplementary figures."
  ), OUT_LEG, useBytes = TRUE)
  unlink(scratch, recursive = TRUE)
  cat("\nReview outputs:\n", OUT_PDF, "\n", OUT_TIF,
      "\n", OUT_LEG, "\n", sep = "")
})
