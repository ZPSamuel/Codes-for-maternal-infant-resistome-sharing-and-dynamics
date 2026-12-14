# Maternal–infant resistome dynamics

R scripts for the analyses of gestational resistance-associated vaginal microbiome trajectories and early-life gut resistome development.

## Run the analyses

Run from the repository root in R. Install the packages if needed:

```r
install.packages(c("dplyr", "tidyr", "ggplot2", "vegan", "irr", "lme4", "glmmTMB", "emmeans", "DHARMa", "broom.mixed", "sandwich"))
source("scripts/01_Maternal_trajectories.R")
source("scripts/02_CST_mgCST_comparison.R")
source("scripts/03_ARG_sharing.R")
source("scripts/04_Longitudinal_patterns.R")
source("scripts/05_Pattern_composition.R")
source("scripts/06_Abundance_contribution.R")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
```

| Script | Analysis |
| --- | --- |
| 01 | Maternal trajectories, gestational ARG richness and detection patterns (Figure 3) |
| 02 | Comparison with CST and mgCST transitions |
| 03 | Maternal–infant sharing and adjusted count models (Figure 4) |
| 04 | Four-timepoint detection patterns (Figure 5) |
| 05 | Class/subtype occurrence and pattern-specific count models (Figure 6) |
| 06 | Pattern/class abundance contributions and fractional logit models (Figure 7) |

Scripts use processed taxonomic profiles, ARG abundance matrices and existing binary detection calls. See `data/README.md` for required inputs. Script 04 must precede 05 and 06. Outputs are written to `results/`. Plotting code provides basic analysis figures; final panel layout is not reproduced.

Participant-level data and clinical metadata are not distributed in this repository. Access is subject to cohort consent and institutional data-sharing requirements.

