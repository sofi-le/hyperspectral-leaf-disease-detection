# Hyperspectral Leaf Disease Detection

A MATLAB pipeline for detecting plant disease from hyperspectral reflectance using
classical spectral methods — **Spectral Angle Mapper (SAM)**, **Euclidean distance**,
and a **combined score with morphological spatial filtering** — validated against a
known ground-truth disease map with precision / recall / F1 / accuracy, a confusion
matrix, and ROC/AUC.

> The current pipeline runs on synthetic
> data. It procedurally generates healthy and diseased leaf imagery, then simulates a
> 30-band hyperspectral cube from it. This makes the methods fully reproducible and the
> ground truth exact, which is ideal for developing and benchmarking detectors — but the
> reflectance is modeled, not measured in the field. See [Roadmap](#roadmap) for how
> real radiometer data would slot in.

## What it does

The script (`src/hyperspectral_disease_detection.m`) runs end-to-end in one pass:

1. Synthetic leaf generation — builds an elliptical leaf with midrib, veins, and
   texture; injects five disease lesions, each with a brown necrotic core and a
   yellowing (chlorosis) halo, at varying severities. Visual changes are kept deliberately
   subtle so the spectral signal, not the RGB appearance, drives detection.
2. Spectral simulation — projects RGB into a 30-band cube spanning 400–700 nm plus a
   NIR-proxy band, with region-specific reflectance weights and disease-driven shifts
   (chlorophyll loss, red-edge shift, NIR reduction). Gaussian sensor noise is added.
3. Detection — normalizes each pixel spectrum, derives a mean-healthy reference, and
   scores every pixel with SAM and Euclidean distance, then fuses them and cleans the
   mask with opening/closing.
4. Validation — thresholds each method (mean + 3σ of healthy tissue) and scores it
   against ground truth; reports per-method metrics, a confusion matrix for the best
   method, a TP/FP/FN performance map, and an ROC curve with AUC.
5. Vegetation indices — computes NDVI, RENDVI, and GNDVI and compares their
   early-disease recall (halo-only pixels) to see which index catches disease soonest.

## Methods

| Method | Idea | Threshold |
| --- | --- | --- |
| Spectral Angle Mapper | Angle between a pixel spectrum and the mean-healthy reference; insensitive to illumination scale | mean + 3σ of healthy SAM |
| Euclidean distance | L2 distance from the reference spectrum | mean + 3σ of healthy distance |
| Combined + spatial | Min-max normalize both scores, average them, then morphological open/close | mean + 1.2σ of healthy combined |



## Requirements

- MATLAB (R2019b+ recommended; uses `vecnorm`, `imshow`, `imagesc`)
- **Image Processing Toolbox** — required for `strel`, `imopen`, `imclose` in the combined method

## Run it

```matlab
cd src
hyperspectral_disease_detection
```

It opens the figures described above and prints the metrics block to the console, e.g.:

```
=== PERFORMANCE METRICS ===

SAM:
  Precision : ...
  Recall    : ...
  F1 Score  : ...
  Accuracy  : ...
```


