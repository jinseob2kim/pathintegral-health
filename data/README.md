# Data

`Hazard2020_Example2_Data.csv`: course of invasive ventilation in 53 patients hospitalized with severe COVID-19, one row per period.
Columns: `id` patient, `from` and `to` state (1 not ventilated, 2 invasive ventilation, 3 discharged alive, 4 dead, `to` = 0 end of observation), `entry` and `exit` day.

The file is Additional file 7 of the following article, unchanged except for its name, and is distributed under the Creative Commons Attribution 4.0 International License (https://creativecommons.org/licenses/by/4.0/):

Hazard D, Kaier K, von Cube M, Grodd M, Bugiera L, Lambert J, Wolkewitz M. Joint analysis of duration of ventilation, length of intensive care, and mortality of COVID-19 patients: a multistate approach. BMC Medical Research Methodology 2020;20:206. https://doi.org/10.1186/s12874-020-01082-z

Its authors reconstructed the data from a figure in: Grein J, Ohmagari N, Shin D, et al. Compassionate use of remdesivir for patients with severe Covid-19. New England Journal of Medicine 2020;382:2327-2336. https://doi.org/10.1056/NEJMoa2007016

The other two data sets are part of R packages: `colon` in survival and `prothr` in mstate.
