### Calculate incubation period from documented rodent-to-human tarnsmission and phylogeography analysis

| File | Use |
| --- | --- |
| `scripts/estimate_incubation_rodent_to_human.R` | Fit the ANDV rodent-to-human incubation period from the Vial et al. 2006 |
| `scripts/get_location_probs.R` | Summarise the BEAST phylogeography log into per-location posterior probabilities, match them to the itinerary dots/dates, and derive incubation days |
| `scripts/plot_incubation_period.R` | Compare the EpiLPS incubation-period fit with the phylogeography-derived distribution and create figure `plots/fig_incubation_vs_seq1.pdf` |

#### Data

Requires the BEAST log file `./data/l041_andv.log`
