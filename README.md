# TTKA | MATLAB

Recover a clean third-order tensor from incomplete observations with sparse corruption and Gaussian noise using ket augmentation and adaptive tensor-train weights.

## Run one experiment

Open this package's root in MATLAB R2020b with Image Processing Toolbox. Use one package at a time because both provide demo_image and demo_video. Each demo sets seed 42, restores the path and random state, and displays the reference, degraded data and TTKA reconstruction when called without outputs.

```matlab
demo_image
demo_video
[X,scores,G,Omega] = demo_image('b','cat.mat');
[X,scores] = demo_video('c','stefan_40.mat');
```

The default image is `desert.mat`. The default video is `stefan_40.mat` (40 grayscale frames, variable WW). For a short installation check, use `demo_video('b','stefan_40.mat',2)`. Omit the third argument for normal stopping. The optional output G is the masked input, and Omega is a logical array with true at observed entries. The two demos use separate parameter sets and one degradation setting each.

The files in dataset come from the authors' experiment folders. The original benchmark owners retain their rights. The included data are for reproducing the experiments. The local working copy contains Sandia Tensor Toolbox 2.5 in lib/tensor_toolbox. The public archive omits its files per section 2 of the supplied license. Both demos run without installing that toolbox. TTKA uses local ket and TT routines.

## Laplace-like penalty

Set the first argument of either demo, or set opts.funchoice. lib/Laplace_fun.m returns the value and derivative with respect to r = abs(x), using the right derivative at zero. The scale e must be positive.

| Code | Name | Value | Derivative |
|---|---|---|---|
| b (default) | rational | r/(e+r) | e/(e+r)^2 |
| a | exponential | 1-exp(-r/e) | exp(-r/e)/e |
| c | arctangent | 2 atan(r/e)/pi | 2e/(pi (e^2+r^2)) |

## Mixed-noise recovery

Both experiments apply 20% salt-and-pepper noise followed by additive Gaussian noise of variance 0.005 before drawing a fixed number of observed scalar entries. The reference is normalized to [0,1]. In RGB, divide WW by 255. For video, normalize the 40-frame sequence by its maximum. The extra Gaussian excursions are retained in the input.

| Parameter | RGB | Video |
|---|---|---|
| Observed fraction | 0.60 | 0.70 |
| gamma (sparse error) | 0.0014 | 0.002 |
| mu1, mu2 (spatial differences) | 0.023, 0.014 | 0.008, 0.03 |
| beta, rho | 0.007, 1e-5 | 0.006, 1e-5 |
| factor_m (columns) | [4 8 4 2] | [64 2 2] |
| factor_n (rows) | [8 4 4 2] | [2 64 2] |
| lambda, kl (weight penalty and adaptive steps) | 500, 20 | 500, 20 |
| epsilon, tol, maxIter | 1e-4, 1e-2, 100 | 1e-4, 1e-2, 100 |
| Earliest stopping iteration | 10 | 5 |

For real observations, copy the options from the corresponding demo. With lib on the path, call `out = TTKA(G,Omega,opts)` and use `out.X` for recovery and `out.S` for sparse errors. Use equally long factor vectors whose products match the width and height. The RGB driver resolves the undefined lambda vector with the paper's 500. Both demos use the selected surrogate for weight estimation and singular-value shrinkage. This resolves the mixed exponential objective and rational derivative in the old video file. The default rational RGB branch follows the type (b) solver. For consistency with the original experiments, solve_alpha retains the source loop and permutation, including its first-increment exit.

The ket transform, its inverse, TT unfolding and refolding, and solve_alpha are local functions in lib/TTKA.m. The stopping test uses the maximum entrywise change in the signal. The two video/image settings use the same two spatial difference matrices.

## Scores and reproducibility

Run `run_demo` to display the RGB comparison and one summary line. Use `[X,scores] = demo_image();` to retrieve the reconstruction and its metrics.

RGB reports RSE and PSNR. Video adds frame-averaged SSIM. The field `scores.psnr` pools all entries of all channels or frames, including observed ones. For normalized data it equals `10*log10(1/mean((ref(:)-X(:)).^2))` dB. Video demos clip the result to [0,1] before evaluation. RGB uses raw output.

`scores.rse` is the Frobenius norm of the error divided by the reference Frobenius norm. SSIM uses valid 11 ¡Á 11 Gaussian windows with sigma 1.5, averaged over channels or frames. The iteration count is in `scores.iterations`.

## Citation

Please cite the following paper if you use this code or its results in your research.

Wenhui Xie, Chen Ling, Hongjin He, and Lei-Hong Zhang. **Robust tensor recovery via a nonconvex approach with ket augmentation and auto-weighted strategy**. *Numerical Linear Algebra with Applications*, 31(6), e2580 (2024). [Publisher page](https://doi.org/10.1002/nla.2580)

```bibtex
@article{Xie2024TTKA,
  author = {Wenhui Xie and Chen Ling and Hongjin He and Lei-Hong Zhang},
  title = {Robust tensor recovery via a nonconvex approach with ket augmentation and auto-weighted strategy},
  journal = {Numerical Linear Algebra with Applications},
  volume = {31},
  number = {6},
  pages = {e2580},
  year = {2024},
  doi = {10.1002/nla.2580}
}
```
