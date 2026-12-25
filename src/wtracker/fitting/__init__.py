# WTracker - written by Noam Tal Hod (noam.hod@weizmann.ac.il)
"""Straight-line track fits.

- material:   the multiple-scattering material model (Highland, per-plane x/X0, the layer list of fit_material_layers)
- covariance: the scattering covariance structure C (V = diag(e^2) + theta2 * C)
- lines:      the three line fits: SVD, CHI2 (Minuit), MLE (Minuit, with the scattering term)
- loo:        leave-one-out (unbiased) residuals
- track_fit:  cluster errors and the fit of one seed into a Track (fit_method = SVD / CHI2 / MLE)
"""
