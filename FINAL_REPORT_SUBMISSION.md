# Digital Image Processing - Homework 3  
**Student:** Mahnoor  
**Course:** Digital Image Processing  
**Submission File:** `FINAL_REPORT_SUBMISSION.md`

---

## Problem 1: Image Registration Using a 2D Similarity Transform

### 1) Objective
Register the moving brain slice image `BrainProtonDensitySliceR10X13Y17.png` to the fixed image `BrainProtonDensitySliceBorder20.png` using corresponding landmarks and a least-squares similarity transform with isotropic scaling.

### 2) Hypothesis
Because both images represent the same anatomy with rotation, translation, and slight scale variation, a 2D similarity transform should align the moving image to the fixed image with low geometric residual error.

### 3) Mathematical Formulation
For each correspondence pair, the similarity model is:

\[
x_i' = a x_i - b y_i + t_x, \quad
y_i' = b x_i + a y_i + t_y
\]

with:
\[
a = s\cos\phi,\quad b = s\sin\phi
\]
where \(s\) is isotropic scale and \(\phi\) is rotation.

For each correspondence pair, the formulation is written as \(X_i\theta = f_i\), where:

- \(f_i = [x_i', y_i']^T\) represents the coordinates of the point in the fixed image.
- \(\theta = [a, b, t_x, t_y]^T\) represents the unknown similarity transformation parameters.
- \(X_i = \begin{bmatrix}x_i & -y_i & 1 & 0\\ y_i & x_i & 0 & 1\end{bmatrix}\) represents the contribution of the moving image point to the system.

Stacking all correspondences gives:
\[
X\theta = f
\]
and the least-squares estimate:
\[
\hat{\theta} = \arg\min_\theta \|X\theta - f\|_2^2
\]
implemented as `theta = X \ f`.

### 4) Language-Independent Algorithm
1. Read fixed and moving images and define matched landmarks.
2. Construct \(X_i\) and \(f_i\) for each correspondence.
3. Stack all equations into global \(X\) and \(f\).
4. Solve least-squares for \(\theta = [a,b,t_x,t_y]^T\).
5. Convert parameters to scale and rotation.
6. Build inverse mapping from output pixel coordinates to moving-image coordinates.
7. For each output pixel, compute intensity using bilinear interpolation.
8. Assign a gray value when inverse-mapped coordinates are outside image bounds.
9. Compute reprojection RMSE between transformed moving points and fixed points.
10. Visualize and save transformed, overlay, and difference results.

### 5) Implementation Notes
- Required manual transform function implemented: `transform.m`
- Assignment wrapper retained: `xformed_image_transform.m`
- Driver script for Problem 1: `solve_problem1.m`
- Prohibited built-ins (`imtransform`, `cp2tform`, `fitgeotform`, `affine2d`, `imwarp`) were not used.

### 6) Results and Evaluation
Estimated parameters:
- \(a = 0.991172\)
- \(b = -0.171793\)
- \(t_x = -36.843982\)
- \(t_y = 6.667439\)
- scale \(s = 1.005950\)
- rotation \(\phi = -9.833014^\circ\)

Reprojection error:
- **RMSE = 0.731408 pixels**

Interpretation:
- The reprojection RMSE of 0.73 pixels indicates that the estimated transformation aligns the corresponding points with sub-pixel accuracy, confirming that the similarity model provides a strong fit.

### 7) Problem 1 Figures (Required)
Include the following outputs in the report:
1. Fixed image: `BrainProtonDensitySliceBorder20.png`
2. Moving image: `BrainProtonDensitySliceR10X13Y17.png`
3. Transformed moving image: `problem1_transformed.png`
4. Difference image: `problem1_difference.png`
5. Overlay image: `problem1_overlay.png`

---

## Problem 2: Cell Segmentation and Area Analysis

### 1) Objective
Segment cells in `Fig1118(a).tif` using two methods (watershed and region growing), then compute cell area statistics.

### 2) Important Definition
In this problem, cells are defined as the gray regions of the image rather than the bright white blobs contained within them.

### 3) Hypothesis
- Watershed segmentation is expected to separate touching cells effectively because it uses gradient-based boundaries derived from the distance transform.
- Region growing is expected to produce smooth, homogeneous regions but may be sensitive to the choice of seeds and similarity threshold.

### 4) Method A: Watershed Segmentation (Language-Independent)
1. Smooth the image to reduce noise.
2. Extract a dark-foreground mask corresponding to cell bodies.
3. Clean mask using morphology and remove small artifacts.
4. Compute distance transform of the foreground.
5. Apply marker control to reduce over-segmentation.
6. Run watershed on the modified topographic surface.
7. Keep valid segmented cells and remove tiny components.
8. Label connected components and compute area statistics.

Very small connected components were removed because they are likely noise or artifacts of over-segmentation rather than actual cells.

### 5) Method B: Region Growing (Language-Independent)
1. Use the same cleaned dark-cell foreground mask.
2. Select seed points from valid regional minima.
3. Grow regions iteratively using neighborhood expansion.
4. Add pixels when intensity difference satisfies a similarity threshold.
5. Post-process and remove small components.
6. Label connected components and compute area statistics.

Very small connected components were removed because they are likely noise or artifacts of over-segmentation rather than actual cells.

### 6) Quantitative Evaluation
For each method:
- Number of segmented cells
- Average area (pixels)
- Standard deviation of area
- Minimum area
- Maximum area

These metrics are printed by `solve_problem2.m` for objective comparison.

### 7) Discussion
- The watershed method was more robust in separating clustered cells, while region growing required careful parameter tuning to avoid leakage between adjacent cells.
- Watershed performs better when many cells touch.
- Region growing is sensitive to seed quality and threshold selection.

### 8) Problem 2 Figures (Required)
Include all generated visual outputs:
1. Original image: `Fig1118(a).tif`
2. Watershed final mask: `problem2_watershed_mask.png`
3. Region-growing final mask: `problem2_region_growing_mask.png`
4. Watershed pipeline figure (MATLAB figure produced by `solve_problem2`)
5. Region-growing pipeline figure (MATLAB figure produced by `solve_problem2`)

---

## Reproducibility / How to Run
- Run Problem 1:
  - `solve_problem1`
- Run Problem 2:
  - `solve_problem2`
- Run both:
  - `run_homework3`

Environment note:
- Problem 2 requires Image Processing Toolbox functions (`imbinarize`, `watershed`, `bwdist`, `regionprops`, etc.).
- If the toolbox is not installed, MATLAB will stop with a clear dependency message.

---

## Files Used in This Submission
- `solve_problem1.m`
- `transform.m`
- `xformed_image_transform.m`
- `solve_problem2.m`
- `run_homework3.m`
- `REPORT.md`
- `FINAL_REPORT_SUBMISSION.md`

---

## References
1. R. C. Gonzalez and R. E. Woods, *Digital Image Processing*, 4th ed.
2. MathWorks Documentation: least-squares systems, image interpolation, watershed segmentation, connected components, and region properties.

