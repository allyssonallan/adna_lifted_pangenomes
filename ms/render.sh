#!/usr/bin/env bash
# Render Manuscript.md and Supplementary_Information.md to DOCX (pandoc) and PDF (pandoc HTML + weasyprint).
set -euo pipefail
for f in Manuscript Supplementary_Information; do
  pandoc ms/$f.md -f markdown+superscript+pipe_tables -t docx --resource-path=. -o ms/$f.docx
  pandoc ms/$f.md -f markdown+superscript+pipe_tables -t html5 -s --embed-resources --resource-path=. --metadata pagetitle="$f" -c ms/style.css -o ms/$f.html
  weasyprint ms/$f.html ms/$f.pdf 2> ms/$f.weasy.log
done
