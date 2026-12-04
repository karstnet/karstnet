"""
Module `_tools._common`
-----------------------

The module `_tools._common` is accessible as `tools`. It contains common functions
for other modules in `_tools` (should not be used directly, "private" functions).
"""

import numpy as np


# =============================================================================
# "Private functions"
# =============================================================================

# ----------------------------------------------------------------------------
def _loglog_fit(
        x_all, 
        y_all, 
        data_points_removed_first_fraction,
        data_points_removed_last_fraction,
        verbose=0):
    """Internal (private) function to fit line on a log log plot.
    """
    n_all = len(x_all)
    
    # Coordinates used for fitting
    n1 = int(data_points_removed_first_fraction * n_all)
    n2 = n_all - int(data_points_removed_last_fraction * n_all)
    # n1 = int(np.round(data_points_removed_first_fraction * n_all))
    # n2 = n_all - int(np.round(data_points_removed_last_fraction * n_all))

    x = x_all[n1:n2]
    y = y_all[n1:n2]

    # ... extract non nan number
    ind = ~np.any((np.isnan(x), np.isnan(y)), axis=0)
    if not ind.all():
        if verbose > 0:
            print(f'WARNING: undefined point (nan) encountered (removed)')

        x = x[ind]
        y = y[ind]

    n_fit = len(x) # number of data points used for fitting

    if n_fit < 2:
        # No fit
        if verbose > 0:
            print(f'WARNING: not enough points ({n_fit}) for line fitting in log-log plot ; try to increase `fit_last_data_points_fraction`"')

        poly_fit_params, poly_fit_params_cov = None, None

    elif n_fit == 2:
        # Fit without uncertainty  
        if verbose > 0:
            print(f'WARNING: fitting on 2 points in log-log plot ; try to increase `fit_last_data_points_fraction`"')
        
        try:
            poly_fit_params = np.polyfit(np.log10(x), np.log10(y), 1, cov=False) # cov=False, i.e. no uncertainty
            poly_fit_params_cov = None

        except:
            if verbose > 0:
                print(f'WARNING: fitting failed [on {n_fit} points (over {n_all})]')
            
            poly_fit_params, poly_fit_params_cov = None, None

    else:
        # Poly-fit
        if verbose > 0:
            print(f'Fitting on {n_fit} points (over {n_all})')

        try:
            poly_fit_params, poly_fit_params_cov = np.polyfit(np.log10(x), np.log10(y), 1, cov=True)

        except:
            if verbose > 0:
                print(f'WARNING: fitting failed [on {n_fit} points (over {n_all})]')
            
            poly_fit_params, poly_fit_params_cov = None, None

    return poly_fit_params, poly_fit_params_cov, x, y, n1, n2
# ----------------------------------------------------------------------------
