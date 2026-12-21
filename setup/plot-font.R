# --- Figure font: Arial in every figure (sourced by setup.R and by the scripts that do not source setup.R) ---
# pdf() (and ggsave to .pdf, pheatmap(filename =)) uses R's Arial metrics (ArialMT, not embedded: the PDF reader shows
# Arial). cairo_pdf(), used where the text has Greek letters, needs family = plot_font: fontconfig resolves "Arial" to
# Arimo, which has the same widths, on every node (setup/fonts/; FONTCONFIG_FILE is set in scripts/interactive-R.sh).
plot_font <- "Arial"
grDevices::pdfFonts(Arial = grDevices::pdfFonts()$ArialMT)
grDevices::pdf.options(family = plot_font)
