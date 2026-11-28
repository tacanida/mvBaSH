"""Regenerate vignettes/mvbash-derivations.Rmd from docs/derivations.md."""
src = open("docs/derivations.md").read()
body = src.split("\n", 1)[1]
hdr = """---
title: "mvBaSH Gibbs sampler: model, full conditionals and corrections"
output: rmarkdown::html_vignette
vignette: >
  %\\VignetteIndexEntry{mvBaSH Gibbs sampler: derivations and corrections}
  %\\VignetteEngine{knitr::rmarkdown}
  %\\VignetteEncoding{UTF-8}
---

<!-- Generated from docs/derivations.md; edit that file and re-run tools/sync_vignette.py. -->
"""
open("vignettes/mvbash-derivations.Rmd", "w").write(hdr + body)
