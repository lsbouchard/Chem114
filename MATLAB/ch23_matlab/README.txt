UCLA Chem 114    |    Chapter 23 laboratory
Data, Uncertainty and Error Analysis

Extract all files to one folder. Select that folder as the MATLAB Current
Folder. Run each line separately at the command prompt.

Base MATLAB experiments
  neighbors23   Compare one, two and 61 wavelengths on the same 60 vials.
  map23         Examine a map of the development vials.

Keep spectra23 with neighbors23 and map23. It generates the Chapter 21 data.
Run scripts in a fresh workspace.

  c = profiles23        Base MATLAB. Learn a nonnegative dictionary on six
                       simulated donors and reconstruct cells from two others.
                       Compare PCA neighbors with instrument batch and donor.
  c = profiles23(true)  Add t-SNE and UMAP in Statistics and Machine Learning
                       Toolbox R2026a or later. Compare c.metrics. Repeat
                       with different settings in a working copy.
