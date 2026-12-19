# Saved campaign inventory

Generated at 2026-12-18T23:53:28+00:00 from the files on disk.

These tables describe stored work. None of the rows establishes a solution. Known-key controls appear separately. The individual experiment logs, source evidence, failed pilots and caveats are in [LABBOOK.md](../LABBOOK.md).

## Rotor searches

The setup count is the number of rotor paths or physical settings visited. Physical repairs count their input candidates. A search with random restarts can miss the right board even if it visits the right position. Different rows overlap. Kept counts the main shortlists. The review CSV gives additional compact archives of the boards reached at the end of a search.

| ID | Body | Family | Orders | Setups or parents | Restarts × moves | Kept |
|---|---|---|---:|---:|---:|---:|
| [by1](by1/settings.json) | BYQMZ | normalized no | 60/60 | 27,418,560 | 3 × 3,700 | 990,000 |
| [e1](e1/settings.json) | EHSTQ | normalized no | 60/60 | 27,418,560 | 16 × 9,100 | 4,200,000 |
| [e2](e2/settings.json) | EHSTQ | normalized slow | 60/60 | 53,782,560 | 8 × 8,800 | 5,100,000 |
| [e3](e3/settings.json) | EHSTQ | normalized no plus every header fit | 60/60 | 27,418,560 | 16 × 10,800 | 21,624,320 |
| [eh1](eh1/settings.json) | EHSTQ | physical | 60/60 | 2,812,500 | 8 × 8,500 | 1,500,000 |
| [ej1](ej1/settings.json) | EHSTQ | physical | 60/60 | 67,392,000 | 8 × 8,900 | 8,100,000 |
| [ej1p](ej1p/settings.json) | EHSTQ | physical repair | 60/60 | 1,800,000 | local edits | 624,270 |
| [ej2](ej2/settings.json) | EHSTQ | physical with every restart saved | 60/60 | 59,904,000 | 8 × 8,200 | 8,518,244 |
| [ej2p](ej2p/settings.json) | EHSTQ | physical repair | 60/60 | 8,518,244 | local edits | 2,400,000 |
| [fk1](fk1/settings.json) | FKQLZ | normalized no | 60/60 | 27,418,560 | 4 × 4,450 | 900,000 |
| [k1](k1/settings.json) | KLJBO | normalized no | 60/60 | 27,418,560 | 16 × 10,400 | 4,500,000 |
| [k2](k2/settings.json) | KLJBO | normalized slow | 60/60 | 51,673,440 | 8 × 8,200 | 5,400,000 |
| [k3](k3/settings.json) | KLJBO | physical | 60/60 | 24,235,200 | 8 × 9,800 | 6,000,000 |
| [k3p](k3p/settings.json) | KLJBO | physical repair | 60/60 | 1,440,000 | local edits | 504,839 |
| [k4](k4/settings.json) | KLJBO | physical with every restart saved | 60/60 | 34,516,800 | 8 × 8,900 | 6,932,213 |
| [k4p](k4p/settings.json) | KLJBO | physical repair | 60/60 | 6,932,213 | local edits | 2,400,000 |
| [r1](r1/settings.json) | RXPSB | normalized no | 60/60 | 27,418,560 | 4 × 4,600 | 2,400,000 |
| [r2](r2/settings.json) | RXPSB | two extra gaps | 60/60 | 27,418,560 | 4 × 8,700 | 1,800,000 |
| [rj1](rj1/settings.json) | RXPSB | physical | 32/32 | 33,663,168 | 8 × 6,100 | 1,920,000 |
| [rj1p](rj1p/settings.json) | RXPSB | physical repair | 32/32 | 960,000 | local edits | 349,932 |
| [rjg1](rjg1/settings.json) | RXPSB | physical with two extra gaps | 32/32 | 14,621,376 | 8 × 4,270 | 1,120,000 |
| [rjg1p](rjg1p/settings.json) | RXPSB | four-gram two-gap repair | 32/32 | 1,120,000 | local edits | 1,099,721 |
| [rjg2](rjg2/settings.json) | RXPSB | physical with two extra gaps | 2/32 | 1,211,364 | 8 × 3,950 | 70,000 |
| [xf1](xf1/settings.json) | XFEDT | normalized no | 60/60 | 27,418,560 | 4 × 4,450 | 900,000 |

## Crib jobs

A job may be an exact phrase, a fragment at one placement, a repetition constraint, or a subset of positions. One guess can need many jobs. Sampled jobs never constitute an exhaustive test of the underlying hypothesis. Totals exclude the plan-only rows, any single interactive tests outside the journals, and controls.

EHSTQ | RXPSB | KLJBO | LXACA | BYQMZ | FKQLZ | XFEDT
---: | ---: | ---: | ---: | ---: | ---: | ---:
10,025 | 12,098 | 12,992 | 6,657 | 0 | 0 | 1

| ID | Body | Family | Jobs saved | State |
|---|---|---|---:|---|
| [e-an1](e-an1/plan.json) | EHSTQ | indicator + exact menu | 24/24 | complete |
| [e-an2](e-an2/plan.json) | EHSTQ | indicator + exact menu | 849/849 | complete |
| [e-autostr](e-autostr/plan.json) | EHSTQ | partition substitution cover | 49/408 | partial |
| [e-br1](e-br1/plan.json) | EHSTQ | local menu | 125/125 | complete |
| [e-br2](e-br2/plan.json) | EHSTQ | substitution cover | 245/245 | complete |
| [e-br3](e-br3/plan.json) | EHSTQ | sampled submenus | 1,873/1,873 | complete |
| [e-br4](e-br4/plan.json) | EHSTQ | substitution cover | 838/838 | complete |
| [e-br5](e-br5/plan.json) | EHSTQ | local menu | 253/253 | complete |
| [e-geo1](e-geo1/plan.json) | EHSTQ | local menu | 441/441 | complete |
| [e-nach](e-nach/plan.json) | EHSTQ | local menu | 14/14 | complete |
| [e-p4-1](e-p4-1/plan.json) | EHSTQ | substitution cover | 204/204 | complete |
| [e-p4-2](e-p4-2/plan.json) | EHSTQ | substitution cover | 117/117 | complete |
| [e-p4-3](e-p4-3/plan.json) | EHSTQ | substitution cover | 71/71 | complete |
| [e-p4-rest](e-p4-rest/plan.json) | EHSTQ | local menu | 342/342 | complete |
| [e-pan](e-pan/plan.json) | EHSTQ | sliding substitution cover | 0/1,444 | plan only |
| [e-pan2](e-pan2/plan.json) | EHSTQ | sliding substitution cover | 454/454 | complete |
| [e-ss](e-ss/plan.json) | EHSTQ | sliding substitution cover | 510/510 | complete |
| [e-talk](e-talk/plan.json) | EHSTQ | local menu | 776/776 | complete |
| [e-town](e-town/plan.json) | EHSTQ | sliding substitution cover | 1,589/1,589 | complete |
| [e-tw1](e-tw1/plan.json) | EHSTQ | repetition | 1,251/1,251 | complete |
| [k-34](k-34/plan.json) | KLJBO | local menu | 441/441 | complete |
| [k-an1](k-an1/plan.json) | KLJBO | indicator + exact menu | 35/35 | complete |
| [k-an2](k-an2/plan.json) | KLJBO | indicator + exact menu | 261/261 | complete |
| [k-an3](k-an3/plan.json) | KLJBO | indicator + exact menu | 270/270 | complete |
| [k-bt](k-bt/plan.json) | KLJBO | substitution cover | 142/142 | complete |
| [k-context](k-context/plan.json) | KLJBO | local menu | 505/505 | complete |
| [k-dr](k-dr/plan.json) | KLJBO | local menu | 1/1 | complete |
| [k-fuel](k-fuel/plan.json) | KLJBO | sampled submenus | 1,977/1,977 | complete |
| [k-holt](k-holt/plan.json) | KLJBO | substitution cover | 26/26 | complete |
| [k-late](k-late/plan.json) | KLJBO | sliding substitution cover | 2,551/2,551 | complete |
| [k-p4a](k-p4a/plan.json) | KLJBO | local menu | 136/136 | complete |
| [k-pieces](k-pieces/plan.json) | KLJBO | sliding substitution cover | 668/829 | partial |
| [k-pos21](k-pos21/plan.json) | KLJBO | sliding substitution cover | 394/1,595 | partial |
| [k-question](k-question/plan.json) | KLJBO | sliding substitution cover | 988/988 | complete |
| [k-road1](k-road1/plan.json) | KLJBO | local menu | 215/215 | complete |
| [k-road3](k-road3/plan.json) | KLJBO | local menu | 1/1 | complete |
| [k-roll](k-roll/plan.json) | KLJBO | sliding substitution cover | 1,629/1,629 | complete |
| [k-scat](k-scat/plan.json) | KLJBO | sampled submenus | 1,158/1,158 | complete |
| [k-tage](k-tage/plan.json) | KLJBO | substitution cover | 462/462 | complete |
| [k-tw1](k-tw1/plan.json) | KLJBO | repetition | 838/838 | complete |
| [k-vall](k-vall/plan.json) | KLJBO | local menu | 22/22 | complete |
| [k-ver](k-ver/plan.json) | KLJBO | indicator + exact menu | 127/127 | complete |
| [k-zahl](k-zahl/plan.json) | KLJBO | substitution cover | 145/145 | complete |
| [lx10](lx10/plan.json) | LXACA | substitution cover | 316/316 | complete |
| [lx11](lx11/plan.json) | LXACA | post-keying segment loss | 392/392 | complete |
| [lx12](lx12/plan.json) | LXACA | shared masks | 836/1,297 | partial |
| [lx13](lx13/plan.json) | LXACA | shared masks | 37/37 | complete |
| [lx2](lx2/tested.txt) | LXACA | exact phrase masks | 1,542/1,542 | complete |
| [lx3](lx3/tested.txt) | LXACA | exact phrase masks | 406/406 | complete |
| [lx4](lx4/plan.json) | LXACA | substitution cover | 112/112 | complete |
| [lx5](lx5/plan.json) | LXACA | substitution cover | 34/34 | complete |
| [lx6](lx6/plan.json) | LXACA | substitution cover | 113/113 | complete |
| [lx7](lx7/plan.json) | LXACA | shared masks | 0/23,169 | plan only |
| [lx8](lx8/plan.json) | LXACA | shared masks | 1,099/1,099 | complete |
| [lx9](lx9/plan.json) | LXACA | indicator + shared masks | 1,658/1,658 | complete |
| [lxc1](lxc1/plan.json) | LXACA | substitution cover | 112/112 | complete |
| [r-an1](r-an1/plan.json) | RXPSB | indicator + exact menu | 23/23 | complete |
| [r-geo1](r-geo1/plan.json) | RXPSB | local menu | 482/482 | complete |
| [r-geo2](r-geo2/plan.json) | RXPSB | local menu | 1,109/1,109 | complete |
| [r-pre1](r-pre1/plan.json) | RXPSB | substitution cover | 299/299 | complete |
| [r-pre3](r-pre3/plan.json) | RXPSB | substitution cover | 57/57 | complete |
| [r-pre4](r-pre4/plan.json) | RXPSB | substitution cover | 19/19 | complete |
| [r-qu3](r-qu3/plan.json) | RXPSB | local menu | 1,677/1,677 | complete |
| [r-roll](r-roll/plan.json) | RXPSB | sliding substitution cover | 0/5,923 | plan only |
| [r-ss](r-ss/plan.json) | RXPSB | sampled submenus | 1,448/1,448 | complete |
| [r-std](r-std/plan.json) | RXPSB | substitution cover | 120/120 | complete |
| [r-town](r-town/plan.json) | RXPSB | sliding substitution cover | 3,665/3,665 | complete |
| [r-tw1](r-tw1/plan.json) | RXPSB | repetition | 3,199/3,199 | complete |
| [xf-word](xf-word/plan.json) | XFEDT | local menu | 1/1 | complete |

## Controls and continuation

Retained controls include gap-archive (DEROP), joint-archive (AWTZK), joint-pilot (AWTZK), lanes-tiny (JBIYH), twin1 (EHTSQ), twin2 (GKVWS), multi-test (NZGRZ), scatter-test (AWTZK), wr-test (WRMKX). These do not count towards a break.

The [rotor CSV](search-jobs.csv) and [crib CSV](menu-jobs.csv) give missing orders or zero-based job ranges, hashes of settings or plans and available review summaries. The [review CSV](reviews.csv) records secondary screens. A completed sweep still needs independent verification of any proposed solution. The [launch record](../logs/jobs.txt) gives start times, tags and command arguments. See the project README for checkpoint details.
