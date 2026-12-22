# Packages the pipeline needs. This file is never run; it lists the packages so
# that renv records them, including ones used only indirectly (rmarkdown and
# knitr for rendering the report, ReactomeGSA for analysis/run_reactomegsa.R).
library(here)
library(readxl)
library(limma)
library(vegan)
library(ggplot2)
library(ggrepel)
library(plotly)
library(DT)
library(knitr)
library(rmarkdown)
library(testthat)
library(ReactomeGSA)
