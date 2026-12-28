UCLA Chem 114    |    MATLAB laboratories

Extract the complete folder. Start MATLAB and set the Current Folder to
the folder containing check114.m (MATLAB in the GitHub ZIP). Run check114. Run verify_labs to exercise the seven new laboratories without opening figures. The preface lists the seven
toolboxes used by optional examples and comparisons. Use MATLAB R2026a
or later for the complete set. Base MATLAB runs the core experiments.

Open one chapter folder at a time in MATLAB and run the following commands
in a fresh workspace. Keep helper functions together. Open examples2 through examples7 and examples9 through examples11
in their own folders. Use the section headings to match examples to the text. The worked statistical
examples use simulated data unless the chapter specifies a dataset.

  ch2_matlab     examples2           Check the pipette limits and variances.
  ch3_matlab     examples3           Compare Poisson counts and test two means.
                 welch3              Base MATLAB calculation for Problem 42.
  ch4_matlab     examples4           Compare paired signals with identical marginals.
  ch5_matlab     examples5           Compare shared and independent noise.
  ch6_matlab     examples6           Propagate noise through two measurements.
  ch7_matlab     examples7           Compare photon-delay estimates and fit a gamma law.
                 likelihood7         Compare a count law with a likelihood.
  ch8_matlab     intervals8          Compare four intervals for one detector.
                 coverage8           Test repeated-sampling coverage.
                 bands8              Predict the signal from a fresh vial.
  ch9_matlab     examples9           Fit calibrations and bootstrap a photon rate.
                 jack9               Jackknife SE, bias and bootstrap for photon rates.
  ch10_matlab     examples10           Calibration and Deming regression.
  ch11_matlab     examples11           Lack of fit, count models and ranks.
  ch12_matlab     power12              Power, sample size and budget planning.
                 simulate12           Repeated experiments and replicate runs.
                 dyes12               Eight lifetime shifts and four adjustments.
                 many12               Simulate 50,000 kinetic screens.
                 adjust12(p)          Helper for both scripts. Give one p-value vector.
  ch13_matlab     posthoc13            Catalyst ANOVA and planned contrast.
                 solvents13           Unequal group sizes and control comparisons.
                 range13              Simulate the two simultaneous cutoffs.
                 rates13              Welch ANOVA on catalyst decay rates.
                 films13              Games-Howell intervals for lifetimes.
                 welch13, games13      Functions for group summaries.
                 qtail13              Studentized range probability for games13.
  ch14_matlab     mann14               Exact and approximate Mann-Whitney tests.
                 signed14             Paired Raman spectra and signed ranks.
                 kruskal14            Rank three catalysts and compare pairs.
                 sign14               Sign test and a median interval in ps.
                 friedman14           Permute catalysts within batches.
  ch15_matlab    precision15          Levene and Brown-Forsythe for three experiments.
                 spread15             Helper for the tests on absolute distances.
                 raman15              All 12,870 assignments of the Raman runs.
                 scales15             Variances of cell potentials and three other examples.
                 bartlett15           Bartlett statistic from sizes and variances.
                 fligner15            Median-centered Fligner-Killeen normal scores.
  ch16_matlab     decay_fit           Check the fitted decay rate.
                 profile_rate        Run immediately after decay_fit.
  ch17_matlab    problem174          Reproduce the constrained fit.
  ch18_matlab     lab18                Scan frequencies and refine candidate minima.
  ch19_matlab    bench19, fit19        Run each script in a fresh workspace.
                 O = toolbox19        Optional solver comparisons and local refinement.
  ch20_matlab     lab20                Investigate uncertainty in a fitted rate.
  ch21_matlab     lab21                Reproduce the spectroscopy case.
                 controls21          Shuffle the concentrations.
                 c = compare21       Tune by nested validation.
  ch22_matlab    lab22               Revisit the intervals from lab21.
                 guard22             Check for background shifts.
                 screen22            Score a binary screen.
                 multi22              Score three crystal forms and compare AUROCs.
                 daycv22              Hold out one acquisition day at a time.
  ch23_matlab    map23               Revisit the same spectra without labels.
                 neighbors23         Check distances against the hidden concentrations.
                 c = profiles23       Explore donor and batch effects.
  ch24_matlab    gp24                Select the next setting by expected improvement.
                 control24           Find a reset policy for a drifting instrument.

  ch25_matlab    learn25             Check gradients on a fitted peak.
                 p = phase25         Rotate the reference at fixed concentration.
                 d = deep25           Requires Deep Learning Toolbox.
                 See the README in that folder for more exercises.
  ch26_matlab    lab26(false)        Check signal processing and simulation.
                 R = toolbox26       Optional PSD, wavelet and decay fit checks.
                 toolbox26(true)     Also launch Curve Fitter in the desktop.
                 a = assay26         Paired randomization, Spearman and BH.
                 D = acquire26       Allan deviation and spectral leakage.
  ch27_matlab    D = recover27       Lock-in detection and spectral recovery.
                 C = coverage27      Repeat 10000 NMR experiments.
  ch28_matlab    lab28(false)        Check the fits, roots and searches.

  ch29_matlab    D = sample29        Sampling, precision and Sobol pairs.
  ch30_matlab    D = ensemble30      Conformer populations and free energies.
  ch31_matlab    D = kinetics31      Reaction clocks and particle filtering.
                 R = infer31         Bootstrap and posterior rate estimates.

Use ch26_matlab for the shared instrument examples in Chapters 26 and 27.
All seven additional programs use base MATLAB. To suppress plots supply
false as the last argument, for example coverage27(10000,false).
The optional toolbox19 uses Optimization Toolbox and Global Optimization
Toolbox. The optional commands compare21(true) in Chapter 21, profiles23(true)
in Chapter 23 and phase25(true) in Chapter 25 use Statistics and Machine Learning Toolbox.
Chapter 26 also offers comparisons with Curve Fitting Toolbox, Signal
Processing Toolbox and Wavelet Toolbox. Keep the Current Folder on the
relevant chapter when running commands from the textbook.

Run jack9 in ch9_matlab. In ch14_matlab run mann14, signed14, kruskal14, sign14
and friedman14 separately from the beginning.
They use base MATLAB and check jackknife, ranksum, signrank, kruskalwallis,
signtest and friedman when the statistics toolbox is available. The
enumerations are for these small datasets only. In Chapter 22, multi22
also checks perfcurve when available.

Run power12 and simulate12 separately from the beginning. Both use base
MATLAB. power12 also checks sampsizepwr and nctcdf if available. Keep the
example inputs for the printed results and edit a copy for another design.

Run dyes12 and many12 separately in ch12_matlab. Keep adjust12.m there.
All three files use base MATLAB. The four output columns of adjust12 are
Bonferroni, Holm, Benjamini-Hochberg and Benjamini-Yekutieli in input
order. Use the full family of raw p-values. See Chapter 12, Section 12.4.

Run posthoc13 and solvents13 separately in ch13_matlab with Statistics and
Machine Learning Toolbox. Check the first two columns of each comparison
matrix for the direction of subtraction. Run range13 in base MATLAB for
the balanced design. See Chapter 13, Section 13.2.

Run rates13 and films13 separately in ch13_matlab for Section 13.3.
Keep welch13, games13 and qtail13 in that folder. Both analyses run in
base MATLAB. The optional ttest2 check in rates13 uses Statistics and
Machine Learning Toolbox. Each row of G gives the two group numbers
(j then i), mean j minus mean i, standard error, degrees of freedom,
lower and upper 95% limits and the adjusted p-value.

For Section 15.1 run precision15 and raman15 separately in ch15_matlab.
Keep spread15 in the same folder. Both scripts use base MATLAB.
The optional comparison in precision15 calls vartestn in Statistics
and Machine Learning Toolbox. In each pair of rows in R the first
uses LeveneAbsolute and the second uses BrownForsythe. The Raman
randomization probabilities apply to a sharp null of no effect
for any run under the randomized mounting design.

Run scales15 in ch15_matlab for Section 15.2. Keep bartlett15 and fligner15
in the same folder. Each row of R gives the Bartlett statistic and p-value
followed by the Fligner-Killeen statistic and p-value. This example uses
base MATLAB and checks Bartlett against vartestn when Statistics and
Machine Learning Toolbox is available.

Problem 42 checks the base calculation against ttest2 when available.
Allow an internet connection for the first run of compare21(true) to
obtain the MathWorks example if the spectra are absent. For reproducible
random draws run the named file from the beginning. Chapters 26 and 28 show
excerpts, sometimes in a different order from the complete file.

  ch26_matlab    work26              Integrate pressure data in Problem THERMO-26.


Eleven labs, the archived C6 data study and the report chapter

CHEMISTRY 114    /    THE ELEVEN LABS AND THE OPTIONAL C6 DATA SET

Extract the entire archive. Open ch32_matlab as the current folder if
using the full-book archive. Use a fresh MATLAB workspace. Run
checkStations for all 36 bench exercises, then checkReports for the
capstone, optional learning examples and independent numerical tests.
These examples require base MATLAB. No network or instrument is used.

Select a station by its guide ID, e.g. d = station114('S8');
Run benchS8a, benchS8b or benchS8c for the three textbook problems.
Eleven lab stations and the optional C6 data study use this convention.
C6 is retired. Use its archived simulation only. The folders in data/<ID>
contain the practice files for the textbook calculations.

The HCl and DCl arrays, the 10 mV/s CV export and the T9 gas records
are archived course observations. The CV peak and step tables, C4,
C5, C6, S3, S4, S6, S8 and T4 examples are simulated. T10 generates
free simulated paths, not a calibrated movie. See the separate guide
package for frame tracking. The classifier and neural network examples
are teaching experiments. Random streams can differ across software.

Report examples     chainC4   intervalC4   scaleS8   zerosT9
Optional learning   predictS6 branchCV componentsS3 isotopeS2 matchT10 compareS8

Do not overwrite the original files. To analyze student measurements
use the station guide and work on a copy. The supplied layouts, noise
and calibrations cannot establish your experimental conditions.

Chapter 7, probability and likelihood

Open ch7_matlab and run likelihood7. It compares the distribution of the count,
the relative likelihood for two hits and the posterior density under prior B.
Run examples7 to check the photon-delay and gamma estimates. Both use base MATLAB.

Chapter 8, intervals (pp. 153-160)

Open ch8_matlab. Run intervals8 for four interval estimates, prior sensitivity
and the effects of sample size. Run coverage8 for the two 10,000-experiment
protocols. Its columns report fractions for mean CI, credible interval,
prediction, posterior prediction and predicting with the mean CI.
Run bands8 to examine the independent fluorescence vial. All use base MATLAB.
