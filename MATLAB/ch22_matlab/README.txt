Chapter 22. Run the classification scripts separately.
screen22 checks ties (ROC area 0.6875). multi22 scores three crystal forms.
daycv22 compares pooled and within-day rankings. perfcurve is optional.
For prediction intervals run lab22, then guard22 for the shift check.
Keep spectra22 and ridge22 in this folder. These three functions repeat
the experiment from Chapter 21 with local file names.
Check your work
  multi22       Accuracy 8/11. Macro OvR area 17/18. Pairwise area 0.95.
               The optional perfcurve check uses the statistics toolbox.
  daycv22       Accuracy 0.75. Within-day AUROC 0.9375. Pooled AUROC 0.875.
  lab22         Ridge test RMSE about 0.0360 mM. All 30 matched intervals
               cover. None covers after the imposed background change.
  guard22       Flag counts [0 30 1]. NaN means no samples were retained.
