# Changelog

## svrep (development version)

- Added a new function
  [`derive_twophase_rep_design()`](https://bschneidr.github.io/svrep/reference/derive_twophase_rep_design.md)
  that adjusts a replicate design’s full-sample and replicate weights to
  account for two-phase sampling.

- The function
  [`get_design_quad_form()`](https://bschneidr.github.io/svrep/reference/get_design_quad_form.md)
  now works on replicate design objects, too.

## svrep 0.9.2

CRAN release: 2026-10-11

- Bug fix: The Antal-Tille bootstrap function could sometimes fail when
  a stratum contained certainty units (i.e., sampling units with a
  sampling probability of 1). This has been fixed and unit tests added
  for edge cases involving certainty units. For
  [\#58](https://github.com/bschneidr/svrep/issues/58). Thanks to GitHub
  user [@gedbe02](https://github.com/gedbe02) for the report and a
  reproducible example.

- Fixed an unhelpful warning message that could occur for quadratic
  forms that have a structurally rank deficient sparse matrix
  representation. For
  [\#59](https://github.com/bschneidr/svrep/issues/59).

## svrep 0.9.1

CRAN release: 2025-10-08

- Patch release to address requests from editorial team at Journal of
  Statistical Software.

  - Added note in the documentation for
    [`estimate_boot_sim_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_sim_cv.md)
    that this function’s output does not have a plot method. The
    closely-related function
    [`estimate_boot_reps_for_target_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_reps_for_target_cv.md)
    does however have a plot method. For
    [\#54](https://github.com/bschneidr/svrep/issues/54).

  - Simplified structure of objects created by
    [`estimate_boot_reps_for_target_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_reps_for_target_cv.md),
    by removing the `function` component of output. For
    [\#54](https://github.com/bschneidr/svrep/issues/54).

## svrep 0.9.0

CRAN release: 2025-09-20

- The ‘survey’ package is now listed under ‘Depends’ rather than
  ‘Imports’. This means it will be attached whenever ‘svrep’ is loaded,
  for example by calling
  [`library(svrep)`](https://bschneidr.github.io/svrep/). For GitHub
  issue [\#51](https://github.com/bschneidr/svrep/issues/51).

- Fully removed `rescale_reps()`, since it was already deprecated in
  favor of the replacement
  [`rescale_replicates()`](https://bschneidr.github.io/svrep/reference/rescale_replicates.md).
  For GitHub issue [\#45](https://github.com/bschneidr/svrep/issues/45).

- Enhanced the functions for choosing the number of bootstrap
  replicates. The output from
  [`estimate_boot_reps_for_target_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_reps_for_target_cv.md)
  now has generic S3 methods like
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`print()`](https://rdrr.io/r/base/print.html). For GitHub issue
  [\#47](https://github.com/bschneidr/svrep/issues/47).

- Added new accessor functions,
  [`get_rep_scale_coefs()`](https://bschneidr.github.io/svrep/reference/get_rep_scale_coefs.md)
  and
  [`get_rep_type()`](https://bschneidr.github.io/svrep/reference/get_rep_type.md).
  For GitHub issue [\#44](https://github.com/bschneidr/svrep/issues/44).

- Some minor internal refactoring to improve memory efficiency and
  speed. For GitHub issue
  [\#46](https://github.com/bschneidr/svrep/issues/46).

- Improvements to examples. Most notably, replaced all instances of
  `dontrun{}` with `donttest{}`. Also removed calls of
  [`library(survey)`](http://r-survey.r-forge.r-project.org/survey/)
  since the ‘survey’ package is now attached whenever ‘svrep’ is loaded.
  For GitHub issue [\#49](https://github.com/bschneidr/svrep/issues/49).

## svrep 0.8.0

CRAN release: 2025-05-18

- Added the doubled half bootstrap of Antal and Tillé (2014), which
  works for single stage designs with simple random sampling or unequal
  probability sampling, with or without replacement. This bootstrap
  method has the advantage of generating integer replication factors.
  Users can call `as_bootstrap_design(..., type = "Antal-Tille")` or
  [`make_doubled_half_bootstrap_weights()`](https://bschneidr.github.io/svrep/reference/make_doubled_half_bootstrap_weights.md).

- Small improvements to vignette on bootstrap methods.

- For two-phase designs, Fay’s generalized replication method now
  defaults to using `mse = FALSE`, as is the default for other designs.

## svrep 0.7.0

CRAN release: 2025-02-09

- Added the successive difference replication method, with functions
  [`as_sdr_design()`](https://bschneidr.github.io/svrep/reference/as_sdr_design.md)
  and
  [`make_sdr_replicate_factors()`](https://bschneidr.github.io/svrep/reference/make_sdr_replicate_factors.md).

- For the generalized bootstrap functions, the default value for the
  argument `tau` is now `1` instead of `auto`. This means that
  generalized bootstrap replicates are not rescaled by default.

- The function `rescale_reps()` has been deprecated in favor of the
  replacement
  [`rescale_replicates()`](https://bschneidr.github.io/svrep/reference/rescale_replicates.md).
  The function
  [`rescale_replicates()`](https://bschneidr.github.io/svrep/reference/rescale_replicates.md)
  uses an argument `new_scale` instead of `tau`, so that users can
  directly specify the desired scale factor after rescaling. Using
  `rescale_reps()` will emit a warning message.

- Added a kernel-based variance estimator (of Breidt, Opsomer, and
  Sanchez-Borrego 2016) for finely stratified or systematic samples.
  This can be used by calling
  `as_fays_gen_rep_design(..., variance_estimator = "BOSB")` or
  `as_gen_boot_design(..., variance_estimator = "BOSB")`. Or you can
  directly create the quadratic form matrix for this estimator using the
  function
  [`make_kernel_var_matrix()`](https://bschneidr.github.io/svrep/reference/make_kernel_var_matrix.md).
  Currently only supports a single auxiliary variable and only the
  Epanechnikov kernel function.

- Added the option `variance_estimator = "Beaumont-Emond"` to the
  generalized replication methods.

- For Fay’s generalized replication, the default value of
  `max_replicates` is now `Inf`, meaning that there is no limit on the
  number of replicates that will be included in the output.

- Functions for Fay’s generalized replication method are now noticeably
  faster.

- Added more detailed documentation to the Rao-Wu-Yue-Beaumont bootstrap
  method.

- Added new options to enable users to speed up the creation of
  replicate weights if they have the ‘torch’ package installed. For more
  details, see
  [`help('svrep-package-options', package = 'svrep')`](https://bschneidr.github.io/svrep/reference/svrep-package-options.md).

## svrep 0.6.4

CRAN release: 2024-04-26

- Fix issue [\#32](https://github.com/bschneidr/svrep/issues/32):
  [`stack_replicate_designs()`](https://bschneidr.github.io/svrep/reference/stack_replicate_designs.md)
  would only accept designs with types known to the ‘survey’ package.
  Fixed to allow other design types such as the random-groups jackknife.

- Added new helper function
  [`shuffle_replicates()`](https://bschneidr.github.io/svrep/reference/shuffle_replicates.md)
  to randomize the order of the columns of replicate weights. This is
  useful, for example, when replicates are created independently in each
  stratum and then combined.

- Added new helper function
  [`subsample_replicates()`](https://bschneidr.github.io/svrep/reference/subsample_replicates.md)
  to retain a random subset of replicates and accordingly increase the
  scale factor used for variance estimation.

- Added new helper function
  [`add_inactive_replicates()`](https://bschneidr.github.io/svrep/reference/add_inactive_replicates.md)
  which allows the user to add “inactive” replicates to a design object,
  so that the matrix of replicate weights has the desired number of
  columns.

- The function
  [`as_fays_gen_rep_design()`](https://bschneidr.github.io/svrep/reference/as_fays_gen_rep_design.md)
  now has a default value of `mse = TRUE`. Setting `mse = FALSE` will
  produce a warning message, since Fay’s generalized replication method
  can sometimes produce large underestimates of variance when
  `mse = FALSE`.

- The function
  [`as_random_group_jackknife_design()`](https://bschneidr.github.io/svrep/reference/as_random_group_jackknife_design.md)
  now returns an object with class `tbl_svy` if the input was also an
  object with class `tbl_svy`.

- Generalized replication based on the Yates-Grundy estimator is now
  much faster due to code refactoring.

## svrep 0.6.3

CRAN release: 2023-09-09

- Bumped version number for CRAN submission. No significant user-facing
  changes: just updates to unit tests and rendering of
  examples/vignettes due to temporary CRAN check issues for the
  development version of R.

## svrep 0.6.2

- Bug fixes:

  - Bumped version number for CRAN submission. No significant
    user-facing changes: just updates to unit tests and rendering of
    examples/vignettes due to temporary CRAN check issues for the
    development version of R.

- Changes specifically for CRAN check:

  - Removed 12 unmarked UTF-8 strings causing a CRAN check note.

  - Removed the LaTeX ‘cases’ formatting from the documentation for
    [`as_random_group_jackknife_design()`](https://bschneidr.github.io/svrep/reference/as_random_group_jackknife_design.md),
    since an old release on MacOS was throwing a LaTeX error when trying
    to build the manual. The formatting might be restored later when
    ‘oldrel’ on CRAN increases to 4.3.X.

## svrep 0.6.1

CRAN release: 2023-08-30

- Added support for Fay’s generalized replication method, specifically
  the version proposed in Fay (1989): the key functions are
  [`as_fays_gen_rep_design()`](https://bschneidr.github.io/svrep/reference/as_fays_gen_rep_design.md)
  and
  [`make_fays_gen_rep_factors()`](https://bschneidr.github.io/svrep/reference/make_fays_gen_rep_factors.md),
  which are nearly identical to the generalized bootstrap functions
  [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
  and
  [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md).

- Added a new variance estimator, `"Deville-Tille"`, useful for balanced
  sampling (including the cube method). Currently only works for
  single-stage designs.

  - The functions
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    and
    [`as_fays_gen_rep_design()`](https://bschneidr.github.io/svrep/reference/as_fays_gen_rep_design.md)
    have a new argument `aux_var_names` meant to be used for the
    `"Deville-Tille"` variance estimator. Similarly,
    [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md)
    and
    [`make_fays_gen_rep_factors()`](https://bschneidr.github.io/svrep/reference/make_fays_gen_rep_factors.md)
    have an argument named `aux_vars`.

## svrep 0.6.0

CRAN release: 2023-07-06

- Added a function
  [`as_random_group_jackknife_design()`](https://bschneidr.github.io/svrep/reference/as_random_group_jackknife_design.md)
  to create random-group jackknife replicates.

- **The creation of generalized bootstrap replicates for designs with
  many observations but few degrees of freedom (e.g., stratified cluster
  samples) is now much faster and more efficient.** This is based on
  using the ‘Matrix’ package–particularly its efficient representation
  of sparse matrices which arise for stratified designs–as well as using
  a compressed representation of designs that use cluster sampling.

- Now using the ‘Matrix’ package to improve speed and memory usage for
  large quadratic forms. This is primarily helpful for making the
  generalized bootstrap computationally feasible for larger datasets.

- Better documentation for the bootstrap methods covered by
  [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md).

- The following functions now work for database-backed survey design
  objects (i.e., objects with the class `DBIsvydesign`):

  - [`as_data_frame_with_weights()`](https://bschneidr.github.io/svrep/reference/as_data_frame_with_weights.md)
  - [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
  - [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md)
  - [`redistribute_weights()`](https://bschneidr.github.io/svrep/reference/redistribute_weights.md)
  - [`calibrate_to_sample()`](https://bschneidr.github.io/svrep/reference/calibrate_to_sample.md)
  - [`calibrate_to_estimate()`](https://bschneidr.github.io/svrep/reference/calibrate_to_estimate.md)

- The function
  [`as_data_frame_with_weights()`](https://bschneidr.github.io/svrep/reference/as_data_frame_with_weights.md)
  has gained an argument `vars_to_keep` which allows the user to
  indicate that they only want to keep a specific list of variables from
  the data. This can be useful, for example, if you only want to keep
  the weights and unique identifiers.

- Minor updates and bug fixes:

  - The function
    [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md)
    now throws an informative error message when you supply an invalid
    value for the `type` argument.

  - Bug Fix: The “Deville-1” and “Deville-2” estimators threw errors for
    strata where one or more units were selected with certainty (i.e.,
    had sampling probabilities of 1). This has now been fixed.

  - Bug Fix: The function
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    could sometimes fail to detect that the input design is a PPS
    design, which caused it to give the user an unnecessary error
    message.

## svrep 0.5.1

CRAN release: 2023-05-17

- New Features:
  - Added argument `exact_vcov = TRUE` to
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    and
    [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md).
    This argument forces the generalized bootstrap variance-covariance
    estimates for totals to exactly match the target variance estimator.
    In other words, this eliminates bootstrap simulation error for
    variance estimates of totals. This is similar to how, for simple
    survey designs, the jackknife and BRR give variance estimates for
    totals that exactly match the Horvitz-Thompson estimates. Using
    `exact_vcov` requires that the number of replicates is strictly
    greater than the rank of the target variance estimator.

  - Added new variance estimators (“Deville 1” and “Deville 2”)
    available to use for the generalized bootstrap, which are
    particularly useful for single-stage PPSWOR designs or for
    multistage designs with one or more stages of PPSWOR sampling. See
    updated documentation for
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    and
    [`make_quad_form_matrix()`](https://bschneidr.github.io/svrep/reference/make_quad_form_matrix.md).

  - If the ‘srvyr’ package is loaded, then functions from ‘svrep’ that
    return survey design objects will always return a `tbl_svy` if their
    input was a `tbl_svy`. This makes it easier to use functions such as
    [`summarize()`](https://dplyr.tidyverse.org/reference/summarise.html)
    or [`mutate()`](https://dplyr.tidyverse.org/reference/mutate.html).
- Bug Fixes:
  - Fixed bug where
    [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md)
    wouldn’t create more than 50 replicates for the Rao-Wu, Preston, or
    Canty-Davison types.

## svrep 0.5.0

CRAN release: 2023-02-07

- This release adds extensive new functionality for two-phase designs.
  The new vignette “Replication Methods for Two-phase Sampling”
  describes the new functionality as well as the underlying statistical
  methods.

  - The function
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    can now create generalized bootstrap weights for two-phase survey
    design objects created with the ‘survey’ package’s
    [`twophase()`](https://rdrr.io/pkg/survey/man/twophase.html)
    function. The user must specify a list of two variance estimators to
    use for each phase,
    e.g. `list('Stratified Multistage SRS', 'Ultimate Cluster')`.

  - The function
    [`make_twophase_quad_form()`](https://bschneidr.github.io/svrep/reference/make_twophase_quad_form.md)
    can be used to create a quadratic form for a two-phase variance
    estimator, by combining quadratic forms from each phase.

  - The helper function
    [`get_nearest_psd_matrix()`](https://bschneidr.github.io/svrep/reference/get_nearest_psd_matrix.md)
    can be used to approximate a quadratic form matrix by the nearest
    positive semidefinite matrix. This can be particularly useful for
    two-phase designs, since the double expansion estimator commonly
    used in practice frequently does not have a variance estimator which
    is positive semidefinite.

- The function
  [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
  has a new argument named `psd_option`, which controls what will happen
  if the target variance estimator has a quadratic form matrix which is
  not positive semi-definite. This can occasionally happen, particularly
  for two-phase designs. By default, the function will warn the user if
  the quadratic form is not positive semi-definite and then
  automatically approximate the matrix by the nearest positive
  semi-definite matrix.

- Added a new function
  [`get_design_quad_form()`](https://bschneidr.github.io/svrep/reference/get_design_quad_form.md),
  which determines the quadratic form matrix of a specified variance
  estimator, by parsing the information stored in a survey design object
  created using the ‘survey’ package.

- Added a new function `rescale_reps()` which implements the rescaling
  of replicate adjustment factors to avoid negative replicate weights.
  This functionality already existed in
  [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
  and
  [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md),
  but now it is implemented with the help of this new function.

- Added helper function
  [`is_psd_matrix()`](https://bschneidr.github.io/svrep/reference/is_psd_matrix.md)
  for checking whether a matrix is positive semi-definite, and added a
  helper function
  [`get_nearest_psd_matrix()`](https://bschneidr.github.io/svrep/reference/get_nearest_psd_matrix.md)
  for approximating a square matrix by the nearest positive
  semi-definite matrix.

- Minor improvements to vignettes, particularly formatting.

## svrep 0.4.1

CRAN release: 2022-12-18

- Minor Updates and Bug Fixes:
  - Fix bug in [\#15](https://github.com/bschneidr/svrep/issues/15),
    where bootstrap conversion of multistage survey design objects with
    [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md)
    would throw an error when user manually specified weights in
    [`svydesign()`](https://rdrr.io/pkg/survey/man/svydesign.html).

  - Creation of Rao-Wu-Yue-Beaumont bootstrap replicate weights is now
    faster and takes less computer memory.

  - Typo fix in vignettes.

## svrep 0.4.0

CRAN release: 2022-12-11

- This release adds several functions for creating bootstrap and
  generalized bootstrap replicate weights. The new vignette “Bootstrap
  methods for surveys” provides guidance for choosing a bootstrap method
  and selecting the number of bootstrap replicates to use, along with
  statistical details and references.

  - Added function
    [`as_bootstrap_design()`](https://bschneidr.github.io/svrep/reference/as_bootstrap_design.md)
    to convert a survey design object to a replicate design with
    replicate weights created using a bootstrap method. This is
    essentially a specialized version of
    [`as.svrepdesign()`](https://rdrr.io/pkg/survey/man/as.svrepdesign.html)
    that supports additional bootstrap methods and has detailed
    documentation about which bootstrap methods can be used for
    different types of sampling designs.

  - Added function
    [`as_gen_boot_design()`](https://bschneidr.github.io/svrep/reference/as_gen_boot_design.md)
    to convert a survey design object to a replicate design with
    replicate weights created using the generalized survey bootstrap.
    The user must supply the name of a target variance estimator (e.g.,
    “Horvitz-Thompson” or “Ultimate Cluster”) used to create the
    generalized bootstrap factors. See the new vignette for details.

  - Added functions to help choose the number of bootstrap replicates.
    The function
    [`estimate_boot_sim_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_sim_cv.md)
    can be used to estimate the simulation error in a bootstrap estimate
    caused by using a finite number of bootstrap replicates. The new
    function
    [`estimate_boot_reps_for_target_cv()`](https://bschneidr.github.io/svrep/reference/estimate_boot_reps_for_target_cv.md)
    estimates the number of bootstrap replicates needed to reduce the
    simulation error to a target level.

  - Added function
    [`make_rwyb_bootstrap_weights()`](https://bschneidr.github.io/svrep/reference/make_rwyb_bootstrap_weights.md),
    which creates bootstrap replicate weights for a wide range of survey
    designs using the method of Rao-Wu-Yue-Beaumont (i.e., Beaumont’s
    generalization of the Rao-Wu-Yue bootstrap method). This function
    can be used directly, or users can specify
    `as_bootstrap_design(type = "Rao-Wu-Yue-Beaumont")`.

  - Added function
    [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md)
    to create replicate adjustment factors using the generalized survey
    bootstrap. The key input to
    [`make_gen_boot_factors()`](https://bschneidr.github.io/svrep/reference/make_gen_boot_factors.md)
    is the matrix of the quadratic form used to represent a variance
    estimator. The new function
    [`make_quad_form_matrix()`](https://bschneidr.github.io/svrep/reference/make_quad_form_matrix.md)
    can be used to represent a chosen variance estimator as a quadratic
    form, given information about the sample design. This can be used
    for stratified multistage SRS designs (with or without replacement),
    systematic samples, and PPS samples, with or without replacement.

- Minor Updates and Bug Fixes:

  - When using
    [`as_data_frame_with_weights()`](https://bschneidr.github.io/svrep/reference/as_data_frame_with_weights.md),
    ensure that the full-sample weight is named `"FULL_SAMPLE_WGT"` if
    the user does not specify something different.
  - For
    [`calibrate_to_estimate()`](https://bschneidr.github.io/svrep/reference/calibrate_to_estimate.md),
    ensure that the output names the list of columns with perturbed
    control columns `col_selection` instead of `perturbed_control_cols`,
    so that the name matches the corresponding function argument,
    `col_selection`.
  - Improvements to documentation (formatting tweaks and typo fixes)

## svrep 0.3.0

CRAN release: 2022-07-05

- Added helper function
  [`as_data_frame_with_weights()`](https://bschneidr.github.io/svrep/reference/as_data_frame_with_weights.md)
  to convert a survey design object into a data frame with columns of
  weights (full-sample weights and, if applicable, replicate weights).
  This is useful for saving data and weights to a data file.

- Added `by` argument to
  [`summarize_rep_weights()`](https://bschneidr.github.io/svrep/reference/summarize_rep_weights.md)
  which allows the specification of one or more grouping variables to
  use for summaries (e.g. `by = c('stratum', 'response_status')` can be
  used to summarize by response status within each stratum).

- Added a small vignette “Nonresponse Adjustments” to illustrate how to
  conduct nonresponse adjustments using
  [`redistribute_weights()`](https://bschneidr.github.io/svrep/reference/redistribute_weights.md).

- Minor Updates and Bug Fixes:

  - Internal code update to avoid annoying but harmless warning message
    about `rho` in
    [`calibrate_to_estimate()`](https://bschneidr.github.io/svrep/reference/calibrate_to_estimate.md).
  - Bug fix for
    [`stack_replicate_designs()`](https://bschneidr.github.io/svrep/reference/stack_replicate_designs.md)
    where designs created with
    `as.svrepdesign(..., type = 'mrbbootstrap')` or
    `as.svrepdesign(..., type = 'subbootstrap')` threw an error.

## svrep 0.2.0

CRAN release: 2022-05-12

- Added functions
  [`calibrate_to_estimate()`](https://bschneidr.github.io/svrep/reference/calibrate_to_estimate.md)
  and
  [`calibrate_to_sample()`](https://bschneidr.github.io/svrep/reference/calibrate_to_sample.md)
  for calibrating to estimated control totals with methods that account
  for the sampling variance of the control totals. For an overview of
  these functions, please see the new vignette “Calibrating to Estimated
  Control Totals”.

  - The function
    [`calibrate_to_estimate()`](https://bschneidr.github.io/svrep/reference/calibrate_to_estimate.md)
    requires the user to supply a vector of control totals and its
    variance-covariance matrix. The function applies Fuller’s proposed
    adjustments to the replicate weights, in which control totals are
    varied across replicates by perturbing the control totals using a
    spectral decomposition of the control totals’ variance-covariance
    matrix.

  - The function
    [`calibrate_to_sample()`](https://bschneidr.github.io/svrep/reference/calibrate_to_sample.md)
    requires the user to supply a replicate design for the primary
    survey of interest as well as a replicate design for the control
    survey used to estimate control totals for calibration. The function
    applies Opsomer & Erciulescu’s method of varying the control totals
    across replicates of the primary survey by matching each primary
    survey replicate to a replicate from the control survey.

- Added an example dataset, `lou_vax_survey`, which is a simulated
  survey measuring Covid-19 vaccination status and a handful of
  demographic variables, based on a simple random sample of 1,000
  residents of Louisville, Kentucky with an approximately 50% response
  rate.

  - An accompanying dataset `lou_pums_microdata` provides person-level
    microdata from the American Community Survey (ACS) 2015-2019
    public-use microdata sample (PUMS) data for Louisville, KY. The
    dataset `lou_pums_microdata` includes replicate weights to use for
    variance estimation and can be used to generate control totals for
    `lou_vax_survey`.

## svrep 0.1.0

CRAN release: 2022-03-30

- Initial release of the package.
