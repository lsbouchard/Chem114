UCLA Chem 114    |    Chapter 25 laboratory
Data, Uncertainty and Error Analysis

Extract all files to one folder. Select that folder as the MATLAB Current
Folder. Run each line separately at the command prompt.

Base MATLAB experiments
  learn25       Check gradients and compare training and validation errors.
  p = phase25   Change the phase reference without changing the vial.
  phase25       Magnitude RMSE about 0.0270 mM in both coordinate systems.

Run scripts in a fresh workspace. For the optional comparison in the last
exercise (25G), run lab21 in the Chapter 21 folder.

With Statistics and Machine Learning Toolbox
  p = phase25(true)     Fit bagged trees, a Gaussian process, a neural network
                       and two SVM classifiers. Record each 2-by-2 matrix.
                       Rows are true 0 and 1. Columns are predicted 0 and 1.

With Deep Learning Toolbox
  d = deep25            Deep Learning Toolbox, CPU. Train the two representations
                       on the phase experiment. Check d.change and d.rmse.
                       The other toolbox is not needed for this comparison.

When changing a design, leave test labels out of all tuning. To draw a
fresh phase sample, change the first seed in a working copy of phase25.m
before starting the comparison. The rotated copy is a paired observation.
