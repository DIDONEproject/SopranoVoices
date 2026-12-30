#!/bin/bash

# Script to run the soprano voice case studies.
# Renders case_studies.qmd, which computes both case studies.

set -euo pipefail

Rscript -e '
quarto::quarto_render(input = "case_studies.qmd")
'
