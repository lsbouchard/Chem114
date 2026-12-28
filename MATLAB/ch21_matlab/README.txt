Chapter 21. Start with lab21. Run controls21 to shuffle vial labels.
Run compare21 to choose a model with nested validation.
The interval calculations in lab21 are developed in Chapter 22.

  lab21         Ridge test RMSE about 0.0360 mM. All 30 matched intervals
               cover. None covers after the imposed background change.
  controls21    Every shuffle gives a scan-split RMSE of zero.
  compare21     Component counts [4 3 10 10 4]. Outer RMSE about 0.0597 mM.
Optional Statistics and Machine Learning Toolbox exercises
  In the Command Window, check ver('stats'), which plsregress.
  c = compare21(true)   Load MathWorks gasoline spectra and compare a training
                       mean with PLS using nested validation. Ratings have no
                       mM units. Expect outer errors of 1.588 and 0.259.
                       The first run can open the MathWorks PLS example
                       and needs internet to cache it in fuel_example.
                       Offline, put spectraTable.mat with NIR and octane
                       in this folder or run compare21 without arguments.

Keep spectra21 and ridge21 with the scripts. Run each in a fresh workspace.
For the unlabeled map, use Chapter 23. Its spectra23 helper generates
the same scans. The separate phase experiment is in Chapter 25.
