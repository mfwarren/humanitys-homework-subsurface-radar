# SAR replay data

[Run the analysis](../../solutions/sar-replay/) · [Checksums and credits](../manifest.csv)

Matt Warren prepared these local, derived measurements for HH-05 in December 2026. Each file records the earliest step shared for that experiment. The files omit raw images, site identities, original scene identifiers, projection metadata, geographic coordinates, original drawings and vector routes. Local indices preserve the spacing and relative positions needed for scoring. Sites, imagery and windows recur across experiments. File counts do not count independent observations.

## Reading the arrays

Use NumPy with `allow_pickle=False`. Arrays are in row-major order. Indices start at zero. A line has 149 stations with 1 m spacing. The normal vertical axis has 98 model settings from 1.25 through 49.75 in steps of 0.5. The fine axis has 195 settings at 0.25 intervals over the same range. Vertical units are arbitrary. A grid step describes sampling, with no claim about resolving power.

A track stores two subpixel offsets, azimuth and slant range, for each of 1,701 overlapping Doppler pairs. Multiply integer ticks by 0.0001 and by the corresponding pixel spacing in metres. A step coefficient times model setting times centred pair index gives phase in radians. Raw section scores below are positive maxima after ellipse screening and before the consecutive-station test. Gains measure predictive improvement over a detrended baseline and may be negative. All scores are fractions unless marked otherwise.

| File | Contents and ordering |
|---|---|
| reference.npz | `ticks` is pairs × 169 points × 2, with 149 line stations followed by two ten-point flanks. `spacing`, 149 `step` values and the archived P10 `score` complete the reference. |
| controls.npz | `raw` has 21 sections. `expected` has 21 × 2 × 102 decisions for P10 then P5 at centres 37 through 138. Rows are reference, two translations, Fourier phase surrogate, six more translations, measured amplitude with randomized pixel phase, then ten pair permutations with seeds 1901 through 1910. |
| pilot.npz | Six `raw`, `P5`, `P10` and `permuted` sections in [pilot order](../pilot.csv). `sensitivity` holds the four nonzero height changes in [table order](../sensitivity.csv). Seven follow-up sections have the prefix `verify_` and include measured amplitude by station. |
| development.json | 13 lines grouped by five sites. Candidate centres and answers are indices. Each of 39 scoring methods has one score per candidate. Reuse the stored order for final tie breaking. |
| challenge.npz | Prefixes `holdout` and `open` hold 9 and 7 lines with selected gain, P10, surface amplitude, answer slot and group index. Centres are 14, 44, 74, 104 and 134. `clear_grid` holds five 25-box comparisons centred at index 12. |
| repeat.npz | Suffixes 0 and 1 refer to two open plots sharing three acquisitions, 2 to the cave and 3 to the tunnel. `day` is a within-plot UTC date index. True `orbit` means ascending. Each acquisition has 25 `surface` means and 25 × 98 gain `profiles` averaging five positions per box. `injected` adds six levels before the box axis. |
| sampling.npz | Prediction gain on three nested grids. `coarse` is 17 × 17 × 98 at 4 m, `half` is 25 × 25 × 195 at 0.5 m and `quarter` is 17 × 17 × 195 at 0.25 m. They share a centre. |
| registration.npz | `gain` on a separate 31 × 25 × 195 grid at 1 m. `packed` contains four components under each of two height assumptions, nominal and 5.05 model units shallower. |
| placement.npz | `raw` spans 117 parallel lines spaced 0.25 m apart and stations 116–159. Line 32 is the reference. Score stations 125–148 after filtering through either 148 or 159. `before` is the signed maximum before both filters on those 24 stations. `packed` contains 169 horizontal placements × four components, in product order from −3 to 3 in 0.5 steps. |
| shaft.npz, cave.npz, tunnel.npz | Unfiltered full fits on 31 × 25 × 98 at 1 m for the shaft and 17 × 17 × 98 at 4 m elsewhere. Boolean `mask` and UTC `day` indices accompany each pass's numbered `track` (positions × pairs × 2), `spacing`, `step` and `fit`. Five cave passes cover three dates. The shaft has one pass and the tunnel two. |

Unpack `packed` using `np.unpackbits(packed, axis=-1, count=nz)` with the corresponding vertical length. Component order is shafts then levels one, two and three. To score the upper fit use the union of levels one and two. The overall mask includes all four components.

The injection responses were computed after tracking. The model coordinate cycles through 8.4, 16.1, 23.3 and 32.6 by box. Phase and orientation varied by pass and box, held constant across five points. The joint oscillation RMS was 0, 2, 5, 10, 20 or 40 percent of the median demeaned track RMS for that scene and plot. Replace just one box with its response in each trial. The other 24 boxes retain their observations.

## Sources and assumptions

* Derived measurements and original summaries by Matt Warren from [ICEYE Open Data](https://www.iceye.com/open-data-program), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes include tracking, local indexing, quantization, fitting, aggregation and synthetic controls. [Pietro Canini's published implementation and experiments](https://github.com/pietro3d/giza-sar-open-check/tree/c65f934a10ac0788edc089f82c8e1d5cbc915248) supplied the P10 reference and earlier controls. See the [MIT notice](../../solutions/sar-replay/CANINI-LICENSE.txt).
* Route references © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), ODbL. The open-ground screen used [ESA WorldCover 2021 v200](https://esa-worldcover.org/en/data-access), CC BY 4.0. Local occupancy tests and candidate answers are approximate. Source databases and land-cover rasters are excluded.
* The shaft labels use simplified volumes based on Georges Castel's drawings published by Zahi Hawass and Manu Seyfzadeh's reconstruction v0.3, excluding the surface passage and solid platform. The cave labels use elliptical sections estimated from [Polish Geological Institute](https://jaskiniepolski.pgi.gov.pl/) chamber descriptions. The tunnel uses two schematic envelopes with a 10.5 × 5 m standard section from the [German Tunnelling Committee](https://www.daub-ita.de/) and a roof at model setting 5. These assumptions leave position, elevation and shape uncertain. No independently registered 3D scans are included.
* Original contributions follow the [repository data policy](../../DATA_POLICY.md). Third-party material retains its own terms. The descriptions above omit site locators under that policy.

The seven verification lines comprise three civilian tunnel crossings followed by four buried sediment targets. Ground evidence for the last two supplied drilled chalk contacts of 4.85 and 4.90 m. We used these as cutoffs for 17-station masks in a separate sensitivity check. Candidate labels and contact summaries are adapted from Gaffney et al., *Internet Archaeology* [55.4](https://doi.org/10.11141/ia.55.4) and [69.19](https://doi.org/10.11141/ia.69.19), [CC BY 3.0](https://creativecommons.org/licenses/by/3.0/). The same survey work informed the open-ground anomaly labels. Ground-penetrating radar and borehole interpretations have different uncertainties. No raw ground survey was distributed or fitted as a 3D target here.
