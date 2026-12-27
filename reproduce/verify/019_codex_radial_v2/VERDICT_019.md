# Radial v2 verification

**Both fresh walls pass on both seeds.** Each dip persisted for the entire 6000-unit read. The first complete run of each seed passed numerical checks. This comparison covers the specified path and window only. The 018 score stands unchanged.

The blind record was locked and checked before unsealing. The key matched the single entry in LOCKS.log before decoding. Hashes are in BLIND_RESULTS_019.sha256 and key.lock.

|Wall|Prediction V|Prediction D/L|Standard V|Standard D/L|Wall result|
|---|---:|---:|---:|---:|---|
|P2_v2|-0.173710796|0.576998844|-0.173787998|0.575650937|PASS|
|P3_v2|-0.171253975|0.588157662|-0.168731517|0.588983433|PASS|

Only prediction sets the marks. Standard flights are shown for context. Each seed must have dip share > 0.5, absolute voltage error ≤ 0.04 Te/e and absolute width error ≤ 0.06. Comparisons use unrounded conditional averages.

|Wall|Seed|Share|PIC V|Abs V error|PIC D/L|Abs width error|Result|
|---|---|---:|---:|---:|---:|---:|---|
|P2_v2|1921|1.000000|-0.178830623|0.005119827|0.546140547|0.030858297|PASS|
|P2_v2|1922|1.000000|-0.176433686|0.002722890|0.560370397|0.016628446|PASS|
|P3_v2|1931|1.000000|-0.169526718|0.001727258|0.580188013|0.007969648|PASS|
|P3_v2|1932|1.000000|-0.169322649|0.001931326|0.582380248|0.005777414|PASS|

## Potential profiles

Differences are PIC minus prediction in Te/e. Linear interpolation maps the 301 prediction nodes onto the 501 PIC radii. RMS weights each node equally. Both raw profiles use zero at the outer boundary. The wall-relative difference subtracts each profile's wall value first. See each difference CSV for the complete curve. Profiles have no independent pass threshold.

|Seed|Wall difference|Raw RMS|Max absolute|Radius of max|Wall-relative RMS|Wall-relative max absolute|
|---|---:|---:|---:|---:|---:|---:|
|1921|-0.05483431|0.05300597|0.06473275|35.82|0.01217073|0.05483431|
|1922|-0.05621200|0.05685243|0.06464581|11.10|0.00799648|0.05621200|
|1931|-0.02974596|0.03003925|0.03840237|37.82|0.00576559|0.02974596|
|1932|-0.03005672|0.03116235|0.03795537|37.82|0.00483331|0.03005672|

## Interpretation and conventions

- Using the radial outer half instead of the equal-volume diagnostic raises measured V by 0.050080 to 0.060412 Te/e on these profiles. The shift exceeds the voltage tolerance in every case. These fresh walls cannot resolve the cause of either 018 failure.
- Repeated 0.93 reductions miss the rounded endpoints slightly. Steps 6 and 8 land directly at the exact specified targets for 8000 total, with no additional 3000 there. The scored radial cut uses cell centers at or above 21 and 23 respectively. For the informational equal-volume cut the same center-selection rule is used.
- The inherited dip test excludes first-cell returns and includes an edge exactly 3 units from the outer boundary. The packet does not specify equality separately. Width is the mean instantaneous width, not a crossing inferred from the average potential. Full and conditional means coincide because every read sample has a dip.
- All results are provisional for the broader selection rule. No independent continuum or lifetime claim follows from these four runs.
