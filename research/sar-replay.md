# Can satellite radar pick out a known underground route?

**The calculations reproduced. The location test failed.** The selected method ranked the mapped crossing first on three of nine held-out lines, one in each of three areas. It needed at least two in each. This gives us a way to test improvements while the physical question in [HH-05](../PROBLEM.md) remains open.

[Run the replay and 3D explorer](../solutions/sar-replay/) · [Data and credits](../data/sar-replay/) · [Original test record](sar-replay-tests.md)

Matt Warren, December 2026, with AI assistance. [Code and evidence at this revision](https://github.com/mfwarren/humanitys-homework-subsurface-radar/tree/17fa127c9a8049f170b5343480b60b84ceef7034) extend the [earlier pilot](radar-pilot.md) and test [Pietro Canini's public P10 implementation](https://github.com/pietro3d/giza-sar-open-check/tree/c65f934a10ac0788edc089f82c8e1d5cbc915248). The [underlying 2022 paper was retracted](https://www.mdpi.com/2072-4292/18/16/2679). We evaluated the public procedure and our own variants. We had no access to a private implementation.

## What the radar score means

At each surface position, the tracker compares overlapping portions of the radar signal and estimates apparent shifts along two image axes. A sinusoidal model tries to explain those shifts. Sweeping the model setting gives a vertical column of scores. A high score means the chosen wave fits well. Surface returns, tracking effects and shared image patches can also produce structure. There is no calibration from these scores to air, rock density or physical depth.

On the same 21-station target window, P10 peaked at station 135 and model setting 13.25. A full harmonic fit peaked at station 136 and 29.75. Prediction gain peaked at station 136 and 30.25. Even within P10, scaling the assumed length and the vertical axis together preserved all 14,602 filtered cells in the original runs. The apparent peak could read 6.625, 13.25 or 26.5. The phase depends on the product of a coefficient and the model setting. An independent constraint on that scale is essential.

## Replication and controls

P10 keeps positive fits that meet an ellipse criterion and span at least ten consecutive stations at the same setting. P5 lowers the run length to five. The original replication matched the 14,602 reference cells and 2,856 archived decisions. With the extra controls, the public replay checks 21 sections × 2 rules × 102 starts, including those earlier decisions. These starts overlap.

* The reference and one of six extra translated lines passed P10 at the fixed start. The two prior translated controls failed there. No pair permutation passed P10 at any start. Preserving pixel amplitude and randomizing phase produced no fixed-start pass, yet 15 of 102 starts passed when searched. Choosing a position after looking changes the question.
* In the [six-line pilot](../data/pilot.csv), 1 of 6 mapped windows and 2 of 18 nearby windows passed. A five-metre change in assumed ground height in either direction removed the only mapped pass. A classifier trained on the first four lines ranked the cave first on one date and last on the other.
* On seven follow-up lines, neither P10 mass nor the frozen classifier won outright. Surface amplitude won three times. Two 17-station masks based on drilled chalk contacts both scored zero at their mapped positions after filtering. Sediment contacts and magnetic anomalies do not establish empty space.

## Testing a new rule

We compared 39 methods on 13 lines from five development groups. Each line earned the fraction of other candidates beaten, with half credit for ties. We averaged within sites and then across sites equally. The winner fit two-axis waves directly after removing a linear trend, learned on alternating blocks and predicted the other blocks in both directions. It averaged gain over 21 stations before maximizing over model settings.

For each new tunnel line we ranked five equally spaced candidate windows. Each area used the three interior answer slots once each. The analyst knew the maps. The scoring function received no answer slot or site identity. The rule needed at least two strict wins per area, a unique advantage over both parallel routes in every area and more total wins than both baselines.

| Outright first places | Selected rule | P10 mass | Surface amplitude |
|---|---:|---:|---:|
| Held-out tunnel lines | 3/9 | 2/9 | 0/9 |
| Open-ground extension | 1/7 | 2/7 | 1/7 |

The open-ground screen required at least 95% open land across the corridor and 100% at the candidate surroundings using grass, crop or bare/sparse classes. It cannot exclude small obstructions. The extension reused known imagery and mixed three survey anomalies with four lines across two reference areas. On a separate 25-box comparison the five known centres ranked 18th, 20th, 4th, 4th and 19th. These are descriptive results. Shared scenes and uncertain nearby geology preclude estimating a detection rate.

## Do repeated observations help?

Two open plots shared the same three images. The cave had five passes on three dates and the tunnel had two on two dates. We gave each UTC date equal weight. Averaging within-image ranks placed both mapped centres 17th of 25. Choosing a location and model setting on the other dates and freezing both gave **zero first-place results with positive gain in 11 attempts**. One gain was positive. The folds share data.

The software could recover an artificial wave added after tracking. At 10% of background RMS, single passes averaged 47% first places, combining ranks gave 71% and combining profiles at a common setting gave 65%. All three scored 4% with no injection. Each level used the same 100 candidate trials across four plots. These tests demonstrate sensitivity to the assumed waveform. Whether actual voids generate it remains unknown.

## What the 3D overlays show

The explorer draws the approximate reference cells in gold. For each vertical plane we counted the highest and lowest tenths of full-fit scores, retaining ties. We weighted outside rates by the number of reference cells at each level so a bright horizontal band cannot win by itself. The columns show the percentage of cells selected **inside / outside**. Fits were averaged within each date and then across dates before ranking.

| Reference | Cells | Highest tenth | Lowest tenth |
|---|---:|---:|---:|
| Shaft | 1,308 | 15.75% / 9.42% | 7.72% / 10.43% |
| Cave | 85 | 0.00% / 10.25% | 7.06% / 10.07% |
| Tunnel | 770 | 4.29% / 12.12% | 8.05% / 10.75% |

High scores concentrated in the shaft mask on its single date. The same pattern did not hold across the other sites. The cave had 8, 10 and 23 low-tail hits on its three dates, but only 6 after averaging fits and ranking again. Reversing the score direction gives no consistent result either. The masks come from plans, descriptions and assumed heights. A projected overlap can be misleading.

Three additional checks show where apparent detail can come from.

* **Placement.** On a separate 1 m grid, the nominal shape ranked 37th of 81 translations by mean prediction gain. Changing the height datum moved it to 22nd. On 117 parallel P10 lines spaced 0.25 m apart, 112 of the 1,362 highest positive cells lay inside the model. The nominal whole shape ranked 489th of 2,197 translations by plane-matched contrast, or 487th with a longer filter boundary. Aligning only the two upper levels moved the third level from 1,099th to 1,124th. The viewer keeps the nominal alignment.
* **Filtering.** A P10 zero can indicate a rejected fit. Before the ellipse and run tests, 965 of 5,242 reference cells fell in the top tenth and 480 in the bottom tenth on those same lines. The explorer limits low-score comparisons to the common full fits.
* **Sampling.** At 208 directly computed midpoint locations, 4 m interpolation shared zero of 220 cells in the union of the strongest 1% sets. Interpolation from 0.5 m shared 143 of 242 at the same vertical intervals. A finer display grid alone cannot establish new spatial resolution.

## A useful next test

Choose a new, non-sensitive civilian site with surveyed boundaries, known elevation errors and surveyed negative areas. Reserve whole sites and dates before fitting. Lock the registration, score direction, depth calibration and pass criteria using other sites. Have a collaborator withhold the map until predictions are recorded. Compare with amplitude and surface-only controls and report localization error in metres alongside failures. These published sites can now be used to develop methods. A new blind evaluation needs fresh data.
