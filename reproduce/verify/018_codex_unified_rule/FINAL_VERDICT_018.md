# Packet 2 verdict

**Partial reproduction. Five of seven point marks met, three of five shapes.** The two radial predictions fail. The strip pair passes together. These are fixed-window tests, with no claim of universal confirmation or asymptotic stability.

The blind record was locked at SHA-256 `378fa40508263209d3ced3c20e710e9be87c290bf61cced7bcf0414cfb18801e` and verified before reading either key. Both files matched Sprint 017 LOCKS.log before decoding. KEY_P1.json (`79b1f534fe86ffdf6603e5d04690b3008e5ba7d97877cfd2338f935a3ad6ef66`) replaces the obsolete radial P1 in KEY_SOLVER.json (`74f2abd398ad770abccef7afabd17e76b6f3e3f6dc9b2d90ebe68bfbbf75b84b`). Used the primary disc forecast, with no choice among alternatives. Rule v2 disclosed disc and strip numbers before replication.

|Point and seed|Independent V|Absolute V error|Other observation and absolute error where applicable|Result|
|---|---:|---:|---|---|
|P1a 1801|−4.529914|0.020086|Negative, SCL|PASS|
|P1a 1802|−4.553036|0.003036|Negative, SCL|PASS|
|P1b 1801|3.145264|0.254736|Positive, inverse|PASS|
|P1b 1802|3.193765|0.206235|Positive, inverse|PASS|
|P2 1821|−0.079037|0.029837|Dip 0.925741, D/L 0.518657, error 0.142343|FAIL width|
|P2 1822|−0.090444|0.041244|Dip 1, D/L 0.593709, error 0.067291|FAIL both|
|P3 1831|−0.155748|0.100548|Dip 1, D/L 0.748570, error 0.000570|FAIL voltage|
|P3 1832|−0.153801|0.098601|Dip 1, D/L 0.750065, error 0.002065|FAIL voltage|
|P4 1841|−44.806548|0.336548|Loss 2.260635, absolute error 0.170635 or 8.16%|PASS|
|P5a 1851|−14.162538|—|Axis dip share 1 and present at end|PASS|
|P5b 1851|−0.353226|—|Above −3 V|PASS|

## Preset comparisons

- Plane forecasts −4.55 and +3.4 V. Correct signs and absolute tolerances 0.6825 and 0.51 V respectively.
- Cylinder forecast (−0.0492, 0.661), sphere (−0.0552, 0.748). V in Te/e. Require dip share >0.5, voltage error ≤0.04 and width error ≤0.06 for each seed. No pooling or conditional width. Cylinder voltage alone is seed dependent against its mark. Sphere voltage discrepancy persists across seeds. Packet rates were used verbatim. The keys differ slightly in precision (P2 start 0.00082683, target 0.00029935 and P3 target 0.00089914).
- Disc forecast −44.47 V and 2.09 with tolerances 4 V and 0.3135. The weak central dip is intermittent while some emitter column retains a well throughout the read.
- Strip requires open V < −8 V with dip kept and mirrored V > −3 V. The matched intervention raises the respective read means by 13.809312 V. Windows differ by design. A positive mirrored voltage or dip disappearance was never required.

All scored rows passed numerical limits. See BLIND_RESULTS_018.md for steps, limits, read windows, diagnostics and excluded attempts. Only one seed per multidimensional case. No later run replaces a locked result. A failed mark establishes a discrepancy in this implementation under the stated conventions. It does not identify its cause.
