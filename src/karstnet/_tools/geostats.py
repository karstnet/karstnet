"""
Module `_tools.geostats`
------------------------

The module `_tools.geostats` is accessible as `tools`. It contains functions
to perform geostatistical analysis, kriging and simulation of a node attribute.
"""

import numpy as np
import networkx as nx
import scipy
import matplotlib.pyplot as plt
import multiprocessing

import karstnet as kn


# =============================================================================
# Variogram on graph
# =============================================================================

# ============================================================================
# Definition of 1D elementary covariance functions:
#   - nugget, spherical, exponential, gaussian, triangular, cubic, sinus_cardinal
#       parameters: w, r
#   - gamma, exponential_generalized, power (non-stationary)
#       parameters: w, r, s (power)
#   - matern
#       parameters: w, r, nu
# ============================================================================
# ----------------------------------------------------------------------------
def cov_nug(h, w=1.0):
    """
    1D-nugget covariance model.

    Function `v = w * f(h)`, where

    * f(h) = 1, if h=0
    * f(h) = 0, otherwise

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_nug'
    return w * np.asarray(h==0., dtype=float)

def cov_sph(h, w=1.0, r=1.0):
    """
    1D-spherical covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = 1 - 3/2 * t + 1/2 * t**3, if 0 <= t < 1
    * f(t) = 0,                        if t >= 1

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_sph'
    t = np.minimum(np.abs(h)/r, 1.) # "parallel or element-wise minimum"
    return w * (1 - 0.5 * t * (3. - t**2))

def cov_exp(h, w=1.0, r=1.0):
    """
    1D-exponential covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = exp(-3*t)

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_exp'
    return w * np.exp(-3. * np.abs(h)/r)

def cov_gau(h, w=1.0, r=1.0):
    """
    1D-gaussian covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = exp(-3*t**2)

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_gau'
    return w * np.exp(-3. * (h/r)**2)

def cov_tri(h, w=1.0, r=1.0):
    """
    1D-triangular covariance model.

    Function `v = w * f(|h|/r)`, where

        * f(t) = 1 - t, if 0 <= t < 1
        * f(t) = 0,     if t >= 1

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_tri'
    t = np.minimum(np.abs(h)/r, 1.) # "parallel or element-wise minimum"
    return w * (1.0 - t)

def cov_cub(h, w=1.0, r=1.0):
    """
    1D-cubic covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = 1 - 7 * t**2 + 35/4 * t**3 - 7/2 * t**5 + 3/4 * t**7, if 0 <= t < 1
    * f(t) = 0,                                                    if t >= 1

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_cub'
    t = np.minimum(np.abs(h)/r, 1.) # "parallel or element-wise minimum"
    t2 = t**2
    return w * (1 + t2 * (-7. + t * (8.75 + t2 * (-3.5 + 0.75 * t2))))

def cov_sinc(h, w=1.0, r=1.0):
    """
    1D-sinus-cardinal covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = sin(pi*t)/(pi*t)

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_sinc'
    # np.sinc(x) = np.sin(np.pi*x)/(np.pi*x)
    return w * np.sinc(h/r)

def cov_gamma(h, w=1.0, r=1.0, s=1.0):
    """
    1D-gamma covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = 1 / (1 + alpha*t)**s, with alpha = 20**(1/s) - 1

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    s : float, default: 1.0
        power

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_gamma'
    alpha = 20.0**(1.0/s) - 1.0
    return w / (1.0 + alpha * np.abs(h)/r)**s

def cov_pow(h, w=1.0, r=1.0, s=1.0):
    """
    1D-power covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = 1 - t**s

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    s : float, default: 1.0
        power

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_pow'
    return w * (1. - (np.abs(h)/r)**s)

def cov_exp_gen(h, w=1.0, r=1.0, s=1.0):
    """
    1D-exponential-generalized covariance model.

    Function `v = w * f(|h|/r)`, where

    * f(t) = exp(-3*t**s)

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        range, should be positive

    s : float, default: 1.0
        power

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)
    """
    # fname = 'cov_exp_gen'
    return w * np.exp(-3. * (np.abs(h)/r)**s)

def cov_matern(h, w=1.0, r=1.0, nu=0.5):
    """
    1D-Matern covariance model (the effective range depends on `nu`).

    Function

    * `v = w * 1.0/(2.0**(nu-1.0)*Gamma(nu)) * u**nu * K_{nu}(u)`

    where

    * `u = np.sqrt(2.0*nu)/r * |h|`
    * Gamma is the function gamma
    * `K_{nu}` is the modified Bessel function of the second kind of \
    parameter `nu`

    Parameters
    ----------
    h : 1D array-like of floats, or float
        value(s) (lag(s)) where the covariance model is evaluated

    w : float, default: 1.0
        weight (sill), should be positive

    r : float, default: 1.0
        parameter "r" (scale) of the Matern covariance, should be positive

    nu : float, default: 0.5
        parameter "nu" of the Matern covariance model

    Returns
    -------
    v : 1D array of floats, or float
        evaluation of the covariance model at `h` (see above)

    Notes
    -----
    1. `cov_matern(h, w, r, nu=0.5) = cov_exp(h, w, 3*r)`
    2. `cov_matern(h, w, r, nu)` tends to `cov_gau(h, w, np.sqrt(6)*r)` when `nu` \
    tends to infinity
    """
    # fname = 'cov_matern'
    v = np.zeros_like(h).astype(float) # be sure that the type is float to avoid truncation
    u = np.sqrt(2.0*nu)/r * np.abs(h)
    u1 = (0.5*u)**nu
    u2 = scipy.special.kv(nu, u)
    i1 = np.isinf(u1)
    i2 = np.isinf(u2)
    if isinstance(h, np.ndarray):
        # array
        ii = ~np.any((i1, i2), axis=0)
        v[ii] = w * 2.0/scipy.special.gamma(nu) * u1[ii] * u2[ii]
        v[i2] = w
    else:
        # one number (float or int)
        if i2:
            v = w
        elif not i1:
            v = w * 2.0/scipy.special.gamma(nu) * u1 * u2
    return v
# ----------------------------------------------------------------------------

# -------------------------------------------------------------------------
def variogram_cloud(
        G, 
        node_attr,
        nsample_start_nodes,
        edge_length_attr=None,
        exclude_nan=True,
        hmax=None,
        seed=None,
        make_plot=True,
        verbose=0,
        **kwargs):
    """
    Computes the variogram cloud for the given node attribute `node_attr` 
    which is assumed to be a scalar (float) or a sequence of floats.

    For each sample pair of nodes i, j, let
    
    - h(i, j) the shortest path length between nodes i and j
    - gamma(i, j) = 0.5*(v[i]-v[j])**2 (gamma values for the attribute) \
    where v[k] is the scalar (or vector) attribute attached to node k

    This method retrieves all points (h(i, j), gamma(i, j)) for which h(i, j) is
    less than or equal to `hmax` (if given), among the `nsample_pair` pairs
    of nodes randomly chosen in the entire graph `G`.

    Parameters
    ----------
    G : networkx.Graph
        input graph

    node_attr : str
        name of the node attribute for which the variogram cloud is computed;
        this node attribute should be a scalar (float) or a sequence of floats

    nsample_start_nodes : int
        number of sample start nodes (randomly chosen) in the original graph; for
        each sample start node i, all nodes j (not equal to i), at distance less 
        than or equal to `hmax` (if specified), are considered for a pair (i, j)
        to be included in the variogram cloud

    edge_length_attr : str, optional
        name of the edge attribute for length (used to compute the distance between
        nodes);
        by default (`None`): the edges have a length of one

    hmax : float, optional
        maximal distance between two nodes to be integrated in the variogram cloud

    exclude_nan : bool, default: `True`
        if `True`, any pair of nodes i, j within a branch, with at least 
        one `nan` value for the considered attribute at these nodes, is 
        excluded from the variogram cloud

    seed : int, optional
        seed to initialize the random number generator

    make_plot : bool, default: `True`
        indicates if the variogram cloud is plotted (in the current
        figure axis)

    verbose : int, default: 0
        verbose mode, larger value implies more info printed

    kwargs : dict
        keyword arguments passed to the function `matplotlib.pyplot.plot`
        (used if `make_plot=True`)

    Returns
    -------
    h : 1d numpy array of floats
        distance between pair of nodes (1st coordinate) of the variogram cloud points

    gamma : 1d or 2d numpy array of floats
        gamma values for the specified attribute of the variogram
        cloud points:
        
        - if the specified attribute (`node_attr`) is a scalar, \
        `gamma` is a 1d array and the points (h, gamma) constitutes the variogram cloud \
        for that attribute (may contains `nan` values if `exclude_nan=False`)
        - if the specified attribute (`node_attr`) is a sequence, \
        `gamma` is a 2d array and the points (h, gamma[:, i]) constitutes the variogram cloud \
        for the component i of that attribute (may contains `nan` values if `exclude_nan=False`)
    
    npair : int
        number of points (pairs of data points considered) in the variogram cloud 
        (length of `h` or `gamma`)

    Examples
    --------
    >>> h, gamma, npair = myKGraph.variogram_cloud('node_prop', nsample_pair=1000, seed=235)
    """

    # Check node attribute
    if node_attr not in kn.utils.get_node_attribute_names(G):
        raise ValueError(f'{node_attr} is not a node attribute')

    # Check edge length attribute
    if edge_length_attr is not None and edge_length_attr not in kn.utils.get_edge_attribute_names(G):
        raise ValueError(f'{edge_length_attr} is not an edge attribute')

    # Set dictionary to convert node label (id) to node index, and vice versa
    node_label2index = {u:i for i, u in enumerate(G.nodes())}
    node_index2label = {i:u for i, u in enumerate(G.nodes())}

    # Get the 2d-array of property values, of shape (n_nodes, n_prop)
    # where n_nodes is the number of nodes in the graph and 
    # n_prop is the number of properties (1 if scalar property)
    n_nodes = G.number_of_nodes()

    prop_dict = nx.get_node_attributes(G, node_attr)
    if len(prop_dict) == 0:
        raise ValueError(f'No value for specified node attribute ({node_attr})')

    v_first = np.asarray(list(prop_dict.values())[0]) # first value entry as array
    if v_first.ndim > 1:
        raise ValueError('Value of the specified attribute should by a scalar or a sequence of scalar (value is an array of dimension greater than 1)')

    n_prop = np.asarray(v_first).size # size of first value entry
    n_nodes = G.number_of_nodes() # total number of nodes

    if len(prop_dict) != n_nodes:
        # There is missing value for some nodes, set default (np.nan)
        if v_first.ndim == 0:
            # attribute is a scalar (n_prop = 1)
            prop_dict = nx.get_node_attributes(G, node_attr, default=np.nan)
        else: # v_first.ndim == 1
            # attribute is a sequence
            prop_dict = nx.get_node_attributes(G, node_attr, default=np.full(n_prop, np.nan))

    try:
        v = np.asarray(list(prop_dict.values())).reshape(G.number_of_nodes(), -1)
    except:
        raise ValueError('Unable to set specified attribute (entry for every node should have the same shape)')

    if np.all(np.isnan(v), axis=0).any():
        raise ValueError('The specified attribute (or one of its component) has only undefined (`nan`) values')

    # Initialize random number generator
    if seed is not None:
        np.random.seed(seed)

    # Compute variogram cloud
    h, gamma = [], []

    if verbose > 0:
        progress_old = 0

    nsample_start_nodes = min(nsample_start_nodes, n_nodes)
    start_node_ind = np.random.choice(n_nodes, nsample_start_nodes, replace=False)

    for k, i in enumerate(start_node_ind):
        if verbose > 0:
            progress = int(k/nsample_start_nodes*100.0)
            if progress > progress_old:
                print(f'Progress: {progress:3d}%')
                progress_old = progress
                
        ui = node_index2label[i]

        vi = v[i]
        if exclude_nan and np.isnan(vi).any():
            continue

        length_dict = nx.single_source_dijkstra_path_length(G, ui, cutoff=hmax, weight=edge_length_attr)
        for uj, hj in length_dict.items():
            vj = v[node_label2index[uj]]
            if exclude_nan and np.isnan(vj).any():
                continue

            h_ij = hj 
            # gamma_ij = 0.5*(G.nodes[ui][node_attr] - G.nodes[uj][node_attr])**2
            gamma_ij = 0.5*(vi - vj)**2

            h.append(h_ij)
            gamma.append(gamma_ij)
        
    if verbose > 0:
        progress = 100
        print(f'Progress: {progress:3d}%')

    h = np.asarray(h)
    gamma = np.asarray(gamma)

    if n_prop == 1:
        gamma = gamma.reshape(-1)

    if make_plot:
        # default linestyle and marker for plot (if not specified)
        if 'linestyle' not in kwargs.keys() and 'ls' not in kwargs.keys():
            kwargs['linestyle'] = ''
        if 'marker' not in kwargs.keys():
            kwargs['marker'] = '.'
        if n_prop == 1:
            plt.plot(h, gamma, **kwargs)
        else: 
            plt.plot(h, gamma, label=[f'index {i}' for i in range(n_prop)], **kwargs)
            plt.legend()

        # Set y-axis min at 0
        plt.gca().autoscale(enable=True, axis='y', tight=False) # recompute ymax ! (otherwise, if ylim has already been set before, ymax is not recomputed and the plot may be cropped)
        plt.ylim(bottom=0) # or plt.ylim(ymin=ymin)

        plt.xlabel('h (distance btween pair of nodes)')
        # plt.xlabel('h')
        # plt.ylabel(r'$1/2(Z(x)-Z(x+h))^2$ (with $Z$ considered variable)')
        plt.ylabel(r'$1/2(Z(x)-Z(x+h))^2$')

    return h, gamma, len(h)
# ----------------------------------------------------------------------------

# -------------------------------------------------------------------------
def variogram_exp_from_variogram_cloud(
        variogramCloud,
        hmax=None,
        ncla=10,
        cla_center=None,
        cla_length=None,
        make_plot=True,
        show_count=True,
        **kwargs):
    """
    Computes the experimental variogram from a given variogram cloud.

    For each pair of nodes i, j within a branch, let
        
    - h(i, j) the length between nodes i and j
    - gamma(i, j) = 0.5*(v[i]-v[j])**2 (gamma values for the property) \
    where v[k] is the property scalar (or vector) of attached to node k

    The variogram cloud consists of all points (h(i, j), gamma(i, j)), with
    h the distance and gamma the gamma value, for which h(i, j) is less than or 
    equal to `hmax` (if given) (see function `variogram_cloud`).

    The mean point in each class is retrieved from the variogram cloud; the
    i-th class is determined by its center `cla_center[i]` and its length
    `cla_length[i]`, and corresponds to the interval
    `]cla_center[i]-cla_length[i]/2, cla_center[i]+cla_length[i]/2]`
    along h (lag) axis (abscissa).

    Parameters
    ----------
    variogramCloud : 3-tuple
        `variogramCloud`=(h, gamma, npair) is a variogram cloud (already computed,
        e.g. returned by the function `variogram_cloud`)

    hmax : float, optional
        maximal distance between two nodes to be integrated in the 
        experimental variogram

    ncla : int, default: 10
        number of classes, the parameter is used if `cla_center=None`, in that
        situation `ncla` classes are considered and the class centers are set to
        
        - `cla_center[i] = (i+0.5)*l, i=0,...,ncla-1`
        
        with l = H / ncla, H being the max of the distance between two points of
        the considered pairs (in the variogram cloud);
        if `cla_center` is specified (not `None`), the number of classes (`ncla`)
        is set to the length of the sequence `cla_center` (ignoring the value
        passed as argument)
    
    cla_center : 1D array-like of floats, optional
        sequence of floats, center of each class (in abscissa) in the experimental
        variogram; by default (`None`): `cla_center` is defined from `ncla` (see
        above)

    cla_length : 1D array-like of floats, or float, optional
        length of each class centered at `cla_center` (in abscissa) in the
        experimental variogram:

        - if `cla_length` is a sequence, it should be of length `ncla`
        - if `cla_length` is a float, the value is repeated `ncla` times
        - if `cla_length=None` (default), the minimum of difference between two \
        sucessive class centers (`np.inf` if one class) is used and repeated `ncla` \
        times
    

    make_plot : bool, default: `True`
        indicates if the experimental variogram is plotted (in the current
        figure axis)

    show_count : bool, default: `True`
        indicates if counters (`cexp`) are displayed on the plot
        (used if `make_plot=True`)

    kwargs : dict
        keyword arguments passed to the function `matplotlib.pyplot.plot`
        (used if `make_plot=True`)

    Returns
    -------
    hexp : 1d or 2d numpy array of floats
        distance (1st coordinate) of the experimental variogram

        - if experimental variogram is computed for one scalar variable \
        (i.e. if `variogramCloud[1]` is a 1d array), then `hexp` is a 1d array
        - if experimental variogram is computed for more than one scalar variable \
        (i.e. if `variogramCloud[1]` is a 2d array), then `hexp` is a 2d array \
        where each column corresponds to each variable 

    gexp : 1d or 2d numpy array of floats
        gamma values (2nd coordinate) of the experimental variogram

        - the shape of the array `gexp` is the same as the shape of `hexp` \
        (see `hexp` above)

    cexp : 1d or 2d numpy array of ints
        counters, i.e. number of points (pairs of data points considered) 
        in each class in the variogram cloud

        - the shape of the array `cexp` is the same as the shape of `hexp` \
        (see `hexp` above)
    """

    h, gamma, npair = variogramCloud

    if hmax is not None:
        ind = h <= hmax
        h = h[ind]
        gamma = gamma[ind]
        npair = len(h)

    if npair == 0:
        print('No point in the variogram cloud (nothing is done).')
        return None, None, None

    # Set classes
    if cla_center is not None:
        cla_center = np.asarray(cla_center, dtype='float').reshape(-1)
        ncla = len(cla_center)
    else:
        length = np.max(h) / ncla
        cla_center = (np.arange(ncla, dtype='float') + 0.5) * length

    if cla_length is not None:
        cla_length = np.asarray(cla_length, dtype='float').reshape(-1)
        if len(cla_length) == 1:
            cla_length = np.repeat(cla_length, ncla)
        elif len(cla_length) != ncla:
            print(f"ERROR: `cla_length` not valid")
            return None, None, None
    else:
        if ncla == 1:
            cla_length = np.array([np.inf], dtype='float')
        else:
            cla_length = np.repeat(np.min(np.diff(cla_center)), ncla)

    # Set gamma as a 2d array
    gamma = gamma.reshape(npair, -1)

    n_prop = gamma.shape[1]

    # Compute experimental variogram
    hexp = np.full((ncla, n_prop), np.nan)
    gexp = np.full((ncla, n_prop), np.nan)
    cexp = np.zeros((ncla, n_prop), dtype='int')

    for i, (c, l) in enumerate(zip(cla_center, cla_length)):
        d = 0.5*l
        ind = np.all((h > c-d , h <= c+d), axis=0)
        ind_not_nan = ~np.isnan(gamma[ind])
        cexp[i] = np.sum(ind_not_nan, axis=0)
        hexp[i] = np.sum(h[ind].reshape(len(h[ind]), 1)*ind_not_nan, axis=0) / cexp[i]
        gexp[i] = np.nanmean(gamma[ind], axis=0)

    # If a scalar property is considered, reshape hexp, gexp and cexp
    if n_prop == 1:
        hexp = hexp.reshape(-1)
        gexp = gexp.reshape(-1)
        cexp = cexp.reshape(-1)

    if make_plot:
        # default linestyle and marker for plot (if not specified)
        if 'linestyle' not in kwargs.keys() and 'ls' not in kwargs.keys():
            kwargs['linestyle'] = 'solid'
        if 'marker' not in kwargs.keys():
            kwargs['marker'] = '+'

        if n_prop == 1:
            plt.plot(hexp, gexp, **kwargs)
            if show_count:
                for i, c in enumerate(cexp):
                    if c > 0:
                        plt.text(hexp[i], gexp[i], str(c), ha='left', va='top')
        else:
            if 'label' in kwargs.keys():
                if kwargs['label'] is not None:
                    label = f"{kwargs['label']} - "
                else:
                    label = 'None'
                del kwargs['label']
            else:
                label = None

            for j in range(n_prop):
                if label is not None:
                    label = f'{label} - index {j}'
                plt.plot(hexp[:, j], gexp[:, j], label=label, **kwargs)
                if show_count:
                    for i, c in enumerate(cexp[:, j]):
                        if c > 0:
                            plt.text(hexp[i, j], gexp[i, j], str(c), ha='left', va='top')
                plt.legend()

        # Set y-axis min at 0
        plt.gca().autoscale(enable=True, axis='y', tight=False) # recompute ymax ! (otherwise, if ylim has already been set before, ymax is not recomputed and the plot may be cropped)
        plt.ylim(bottom=0) # or plt.ylim(ymin=ymin)

        plt.xlabel('h (distance btween pair of nodes)')
        # plt.xlabel('h')
        # plt.ylabel(r'$1/2(Z(x)-Z(x+h))^2$ (with $Z$ considered variable)')
        plt.ylabel(r'$1/2(Z(x)-Z(x+h))^2$')
    
    return hexp, gexp, cexp
# -------------------------------------------------------------------------

# =============================================================================
# Kriging and Sequential Gaussian Simulation (SGS) on graph
# =============================================================================

# ----------------------------------------------------------------------------
def krige_node_attribute(
        G,
        cov_fun,
        node_attr,
        err_std=0.0,
        edge_length_attr=None,
        method=None,
        mean=None,
        var=None,
        neighbors_on_same_branch_only=False,
        branches=None,
        use_unique_neighborhood=False,
        searchRadius=None,
        nneighborMax=12,
        update_graph=True,
        kriging_est_node_attr=None,
        kriging_std_node_attr=None,
        i0=None, 
        i1=None,
        pid=None,
        verbose=1):
    """
    Interpolates a node attribute on a graph by kriging.

    Parameters
    ----------
    G : networkx.Graph
        input graph

    cov_fun : function
        model covariance function in 1D, that returns the covariance value for a given distance between two nodes; 
        this function should be vectorized, i.e. it can be applied to an array of distances and should return an array 
        of covariance values of the same shape

    node_attr : str
        name of the node attribute to be kriged

    err_std : float, or str, default : 0.0
        standard deviation of error (zero-mean Gaussian of given std):

        - if float: the same error std is used for data at any graph node
        - if str: name of the node attribute of the error std

    edge_length_attr : str, optional
        name of the edge attribute for length (used to compute the distance between
        nodes);
        by default (`None`): the edges have a length of one

    method : str {'simple_kriging', 'ordinary_kriging'}, optional
        type of kriging; 
        by default (`None`): the method is set to 'ordinary_kriging' if `mean` is `None`, 
        otherwise it is set to 'simple_kriging';

        notes:

        - if `method='simple_kriging'` and `mean` is `None`, then `mean` is set to the mean of \
        the known values of the node attribute `node_attr` \
        (and simple kriging is performed with this mean value)
        - if `method='ordinary_kriging'`, the parameters `mean` and `var` must be set to `None` \
        (and ordinary kriging is performed)

    mean : float, or str, optional
        kriging mean value:

        - if float: the value is used at all graph nodes; 
        - if str: name of the node attribute for the mean 
        
        by default (`None`), the mean of the known values of the node attribute `node_attr` is used
        
    var : float, or str, optional
        kriging variance value :
        - if float: the value is used at all graph nodes; 
        - if str: name of the node attribute for the variance 

    neighbors_on_same_branch_only : bool, default: False
        - if `True`: only neighbors on the branch of the estimated graph node are used
        - if `False`: neighbors everywhere in the graph are used

        note: `neighbors_on_same_branch_only=True` requires `branches` (see below)
        
    branches : list, optional
        list of branches, required if `neighbors_on_same_branch_only=True`;
        each element (branch) is a list of node labels, typically `branches=kg.branches`
        should be used, where `kg` is the parent `KGraph` of `G`
        
    use_unique_neighborhood : bool, default: False
        indicates if a unique neighborhood is used:

        - if True: data at any graph node is taken into account, and the kriging matrix \
        is computed once; the parameters `searchRadius`, `nneighborMax` are not used
        - if False: only data at graph node within a search neighborhood are \
        taken into account according to `searchRadius`, `nneighborMax`

        note: `use_unique_neighborhood=True` is not compatible with `neighbors_on_same_branch_only=True`

    searchRadius : float, optional
        if specified, i.e. not `None`: search radius, i.e. 
        the data at graph node at distance to the estimated graph node greater 
        than `searchRadius` are not taken into account in the kriging system;
        can be set to e.g. 1.2 times the range of the covariance function `cov_fun`

    nneighborMax : int, default: 12
        maximal number of neighbors (data at graph nodes) taken into account in the
        kriging system; the data at graph nodes the closest to the estimated graph node are
        taken into account;
        note: if `nneighborMax=None` or `nneighborMax<0`, then `nneighborMax` is
        set to the number of graph nodes with informed data

    update_graph : bool, default True
        - if `True`: the kriging estimates is set as a node attribute (named \
        `kriging_est_node_attr` (see below)) and the kriging standard deviation \
        is set as a node attribute (named `kriging_std_node_attr` (see below))
        - if `False`: the graph is not updated (`kriging_est_node_attr` and \
        `kriging_std_node_attr` are not used)

    kriging_est_node_attr : str, optional
        name of the node attribute in output for kriging estimates;
        by default (`None`),  the name `node_attr` + '_krig_est' is used

    kriging_std_node_attr : str, optional
        name of the node attribute in output for kriging standard deviation;
        by default (`None`),  the name `node_attr` + '_krig_std' is used

    i0 : int, optional
        starting index in `list(G.nodes())` of nodes to be kriged (used with multiprocessing)

    i1 : int, optional
        ending index (excluded) in `list(G.nodes())` of nodes to be kriged (used with multiprocessing)

    pid : int, optional
        process id of the caller (used with multiprocessing)

    verbose : int, default: 1
        verbose mode, higher implies more printing (info)

    Returns
    -------
    kriging_est : dict
        dictionary with node labels as keys and kriging estimates as values

    kriging_std : dict
        dictionary with node labels as keys and kriging standard deviation as values
    """
    if verbose > 0:
        if pid is not None:
            pid_str = f'[pid={pid}] '
        else:
            pid_str = ''

    # Check cov_fun
    if not callable(cov_fun):
        raise ValueError(f'{pid_str}`cov_fun` must be a callable function')

    # Check node attribute
    if node_attr not in kn.utils.get_node_attribute_names(G):
        raise ValueError(f'{pid_str}{node_attr} is not a node attribute')

    # Check edge length attribute
    if edge_length_attr is not None and edge_length_attr not in kn.utils.get_edge_attribute_names(G):
        raise ValueError(f'{pid_str}{edge_length_attr} is not an edge attribute')

    # Check neighbors_on_same_branch_only
    if neighbors_on_same_branch_only:
        if branches is None:
            raise ValueError(f'{pid_str}`branches` is required with `neighbors_on_same_branch_only=True`')

        if use_unique_neighborhood:
            raise ValueError(f'{pid_str}`use_unique_neighborhood=True` is incompatible with `neighbors_on_same_branch_only=True`')
        
    # # Set dictionary to convert node label (id) to node index, and vice versa
    # node_label2index = {u:i for i, u in enumerate(G.nodes())}
    # #node_index2label = {i:u for i, u in enumerate(G.nodes())}

    if update_graph:
        # Set node attribute names for output
        if kriging_est_node_attr is not None:
            if not isinstance(kriging_est_node_attr, str):
                raise ValueError(f'{pid_str}`kriging_est_node_attr` must be a string (node attribute name)')
        else:
            kriging_est_node_attr = f'{node_attr}_krig_est'

        if kriging_std_node_attr is not None:
            if not isinstance(kriging_std_node_attr, str):
                raise ValueError(f'{pid_str}`kriging_std_node_attr` must be a string (node attribute name)')
        else:
            kriging_std_node_attr = f'{node_attr}_krig_std'

    # Get the dictionary of node attribute (property) to be kriged
    prop_dict = nx.get_node_attributes(G, node_attr)
    if len(prop_dict) == 0:
        raise ValueError(f'{pid_str}No value for specified node attribute ({node_attr})')

    v_first = np.asarray(list(prop_dict.values())[0]) # first value entry as array
    if v_first.ndim > 0:
        raise ValueError(f'{pid_str}Value of the specified attribute should by a scalar')

    # - set nan at uninformed nodes
    prop_dict = nx.get_node_attributes(G, node_attr, default=np.nan)

    # Covariance function and value at 0
    # cov0 = cov_fun(np.array([0.]))[0] # covariance function at origin (lag=0)
    cov0 = cov_fun(0.0) # covariance function at origin (lag=0)

    # Compute default mean value
    tmp = np.asarray(list(prop_dict.values()))
    if np.isnan(tmp).all():
        mean_default = 0.0
    else:
        # Set mean of data values
        mean_default = np.nanmean(tmp)

    # Method
    if method is None:
        if mean is not None:
            method = 'simple_kriging'
        else:
            method = 'ordinary_kriging'

    # Method and mean, var
    if method == 'simple_kriging':
        ordinary_kriging = False
        # Set / get the dictionary of mean kriging values
        if mean is not None:
            if isinstance(mean, float) or isinstance(mean, int):
                mean_dict = {u: float(mean) for u in G.nodes()}

            elif isinstance(mean, str):
                mean_dict = nx.get_node_attributes(G, mean, default=np.nan)
                if np.isnan(np.asarray(list(mean_dict.values()))).any():
                    raise ValueError(f'{pid_str}Specified mean is not defined at all graph nodes')
            
            else:
                raise ValueError(f'{pid_str}Specified mean is not valid')

        else:
            mean_dict = {u: mean_default for u in G.nodes()}
    
        if var is not None:
            # Set / get the dictionary of "variance update"
            if isinstance(var, float) or isinstance(var, int):
                tmp = np.sqrt(var/cov0)
                var_update_dict = {u:tmp for u in G.nodes()}

            elif isinstance(var, str):
                var_update_dict = nx.get_node_attributes(G, var, default=np.nan)
                if np.isnan(np.asarray(list(var_update_dict.values()))).any():
                    raise ValueError(f'{pid_str}Specified var is not defined at all graph nodes')

                var_update_dict = {k: np.sqrt(v/cov0) for k, v in var_update_dict.items()}

            else:
                raise ValueError(f'{pid_str}Specified var is not valid')

    elif method == 'ordinary_kriging':
        if mean is not None or var is not None:
            raise ValueError(f"{pid_str}With `method='ordinary_kriging'`, `mean` and `var` must be `None`")
 
        ordinary_kriging = True
        # mean, var = None, None

    else:
        raise ValueError(f'{pid_str}`method` ({method}) unknown')

    # List of data node labels / index
    data_node_labels = [u for u, v in prop_dict.items() if not np.isnan(v)]

    # Number of data nodes 
    n = len(data_node_labels)

    # Number of nodes in the graph
    n_nodes = G.number_of_nodes()
    if i0 is None:
        i0 = 0
    if i1 is None:
        i1 = n_nodes

    node_list = list(G.nodes())[i0:i1]
    node_list_len = i1 - i0

    if n == 0:
        if ordinary_kriging:
            krig_est_dict = {u: 0.0 for u in node_list}

            tmp = float(np.sqrt(cov0))
            krig_std_dict = {u: tmp for u in node_list}

        else: # simple kriging
            krig_est_dict = {u: float(mean_dict[u]) for u in node_list}

            tmp = float(np.sqrt(cov0))
            if var is not None:
                krig_std_dict = {u: tmp*var_update_dict[u] for u in node_list}
            else:
                krig_std_dict = {u: tmp for u in node_list}

        if update_graph:
            # Set node attributes (output)
            nx.set_node_attributes(G, krig_est_dict, kriging_est_node_attr)
            nx.set_node_attributes(G, krig_std_dict, kriging_std_node_attr)

        return krig_est_dict, krig_std_dict
    
    # Get the dictionary of error variance
    if err_std is None:
        err_std = 0.0

    if isinstance(err_std, float) or isinstance(err_std, int):
        err_var = err_std**2
        err_var_dict = {u:err_var for u in data_node_labels}

    elif isinstance(err_std, str):
        err_var_dict = nx.get_node_attributes(G, err_std)
        if np.any(np.asarray([u not in err_var_dict.keys() for u in data_node_labels])):
            raise ValueError(f'{pid_str}Specified error std is must be defined at all data nodes')
        
        err_var_dict = {u:s**2 for u, s in err_var_dict.items()}

    # Do kriging of nodes in node_list
    if use_unique_neighborhood:
        # Initialize 
        # - kriging matrix (mat) of order nmat
        # - right hand side of all kriging systems (b), matrix of dimension nmat x node_list_len
        if ordinary_kriging:
            nmat = n+1
            mat = np.ones((nmat, nmat))
            mat[-1,-1] = 0.0
        else:
            nmat = n
            mat = np.ones((nmat, nmat))

        b = np.ones((nmat, node_list_len))

        # Set kriging matrix (mat) and right hand side of all kriging systems (b)
        for i, ui in enumerate(data_node_labels):
            length_dict = nx.single_source_dijkstra_path_length(G, ui, cutoff=None, weight=edge_length_attr)
            h = np.asarray([length_dict[u] for u in data_node_labels])
            mat[i, :n] = cov_fun(h)
            h = np.asarray([length_dict[u] for u in node_list])
            b[i, :] = cov_fun(h)
        
        # Add error variance on the diagonal of the kriging matrix
        for i, u in enumerate(data_node_labels):
            mat[i, i] = mat[i, i] + err_var_dict[u]

        # Solve all kriging systems
        w = np.linalg.solve(mat, b) # w: matrix of dimension nmat x n_nodes

        # Kriged values
        if mean is not None:
            # simple kriging
            if var is not None:
                tmp = np.asarray([1.0/var_update_dict[ui] * (prop_dict[ui] - mean_dict[ui]) for ui in data_node_labels]).dot(w)
                krig_est_dict = {u: float(mean_dict[u] + var_update_dict[u]*v) for u, v in zip(node_list, tmp)}
            else:
                tmp = np.asarray([prop_dict[ui] - mean_dict[ui] for ui in data_node_labels]).dot(w)
                krig_est_dict = {u: float(mean_dict[u] + v) for u, v in zip(node_list, tmp)}
        else:
            # ordinary kriging
            tmp = np.asarray([prop_dict[ui] for ui in data_node_labels]).dot(w[:n, :])
            krig_est_dict = {u: float(v) for u, v in zip(node_list, tmp)}

        # Kriged standard deviation
        tmp = np.sqrt(np.maximum(0.0, cov0 - np.array([np.dot(w[:,i], b[:,i]) for i in range(node_list_len)])))
        krig_std_dict = {u: float(v) for u, v in zip(node_list, tmp)}

    else:
        # Limited search neighborhood

        # Set dmax (search radius)
        if searchRadius is not None:
            if searchRadius <= 0.0:
                raise ValueError(f'{pid_str}`searchRadius` not valid (negative)')

        dmax = searchRadius

        if nneighborMax is None or nneighborMax > n or nneighborMax < 0:
            nneighborMax = n

        # Initialize kriging matrix, second member and property values at neigbhors
        mat = np.ones((nneighborMax+1, nneighborMax+1))
        b = np.ones(nneighborMax+1) 
        prop_val = np.ones(nneighborMax)

        # Initialize the dictionaries of kriging estimates and standard deviation
        krig_est_dict = {u:np.nan for u in node_list}
        krig_std_dict = {u:np.nan for u in node_list}

        if verbose > 0:
            progress_old = 0

        for k, u in enumerate(node_list):
            if verbose > 0:
                progress = int(k/node_list_len*100.0)
                if progress > progress_old:
                    print(f'{pid_str}Kriging: {progress:3d}%')
                    progress_old = progress
            
            if u in data_node_labels and err_var_dict[u] == 0.0:
                krig_est_dict[u] = prop_dict[u]
                krig_std_dict[u] = 0.0
                continue
            
            length_dict = nx.single_source_dijkstra_path_length(G, u, cutoff=dmax, weight=edge_length_attr)
            length_keys_list = list(length_dict.keys())
            ind = np.argsort(np.asarray(list(length_dict.values())))
            neighbor_labels = []
            nn = 0

            if neighbors_on_same_branch_only:
                # Get branch id
                br_ids = G.nodes[u]['branch_ids_list']

                for i in ind:
                    ui = length_keys_list[i]
                    if not np.isnan(prop_dict[ui]) and np.any(np.asarray([ui in branches[id] for id in br_ids])):
                        prop_val[nn] = prop_dict[ui]
                        b[nn] = cov_fun(length_dict[ui])
                        neighbor_labels.append(ui)
                        nn = nn+1
                        if nn >= nneighborMax:
                            break

            else:
                for i in ind:
                    ui = length_keys_list[i]
                    if not np.isnan(prop_dict[ui]):
                        prop_val[nn] = prop_dict[ui]
                        b[nn] = cov_fun(length_dict[ui])
                        neighbor_labels.append(ui)
                        nn = nn+1
                        if nn >= nneighborMax:
                            break

            if nn == 0:
                if mean is not None:
                    # simple kriging
                    krig_est_dict[u] = float(mean_dict[u])
                else:
                    # ordinary kriging
                    krig_est_dict[u] = mean_default

                krig_std_dict[u] = float(np.sqrt(cov0))
                continue
                
            for i in range(nn-1):
                ui = neighbor_labels[i]
                for j in range(i+1, nn):
                    uj = neighbor_labels[j]
                    h = nx.dijkstra_path_length(G, source=ui, target=uj, weight=edge_length_attr)
                    # h = nx.shortest_path_length(G, source=ui, target=uj, weight=edge_length_attr, method='dijkstra')
                    cov_h = cov_fun(h)
                    mat[i, j] = cov_h
                    mat[j, i] = cov_h
                
                mat[i, i] = cov0 + err_var_dict[ui]
            
            mat[nn-1, nn-1] = cov0 + err_var_dict[neighbor_labels[nn-1]]

            if ordinary_kriging:
                nmat = nn+1
                mat[nn, :] = 1.0
                mat[:, nn] = 1.0
                mat[nn, nn] = 0.0
                b[nn] = 1.0
            
            else:
                nmat = nn

            # Solve kriging system
            w = np.linalg.solve(mat[:nmat, :nmat], b[:nmat]) # w: vector of dimension nmat

            if mean is not None:
                # simple kriging
                if var is not None:
                    krig_est_dict[u] = float(mean_dict[u] + var_update_dict[u] * (np.asarray([1.0/var_update_dict[ui] for ui in neighbor_labels])*(prop_val[:nn] - np.asarray([mean_dict[ui] for ui in neighbor_labels]))).dot(w))
                else:
                    krig_est_dict[u] = float(mean_dict[u] + (prop_val[:nn] - np.asarray([mean_dict[ui] for ui in neighbor_labels])).dot(w))
            else:
                # ordinary kriging
                krig_est_dict[u] = float(prop_val[:nn].dot(w[:nn]))

            # Kriged standard deviation
            krig_std_dict[u] = float(np.sqrt(np.maximum(0.0, cov0 - b[:nmat].dot(w))))
        
        if verbose > 0:
            progress = 100
            if progress > progress_old:
                print(f'{pid_str}Kriging: {progress:3d}%')
                progress_old = progress

    if var is not None:
        krig_std_dict = {u: var_update_dict[u]*v for u, v in krig_std_dict.items()}

    if update_graph:
        # Set node attributes (output)
        nx.set_node_attributes(G, krig_est_dict, kriging_est_node_attr)
        nx.set_node_attributes(G, krig_std_dict, kriging_std_node_attr)
    
    return krig_est_dict, krig_std_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def krige_node_attribute_mp(
        G,
        cov_fun,
        node_attr,
        err_std=0.0,
        edge_length_attr=None,
        method=None,
        mean=None,
        var=None,
        neighbors_on_same_branch_only=False,
        branches=None,
        use_unique_neighborhood=False,
        searchRadius=None,
        nneighborMax=12,
        update_graph=True,
        kriging_est_node_attr=None,
        kriging_std_node_attr=None,
        verbose=1,
        nproc=-1):
    """
    Computes the same as the function :func:`krige_node_attribute`, using multiprocessing.

    All the parameters except `nproc` are the same as those of the function
    :func:`krige_node_attribute`.

    This function launches parallel processes [parallel calls of the
    function :func:`krige_node_attribute`]; the set of nodes to be kriged is distributed in a 
    balanced way over the processes.

    The number of processes used (in parallel) is determined by the parameter `nproc` 
    (int, default: -1); a negative number (or zero), -n <= 0, can be specified 
    to use the total number of cpu(s) of the system except n; `nproc` is finally
    at maximum equal to `G.number_of_nodes()` but at least 1 by applying:
        
    - if `nproc >= 1`, then `nproc = max(min(nproc, G.number_of_nodes()), 1)` is used
    - if `nproc = -n <= 0`, then `nproc = max(min(nmax-n, G.number_of_nodes()), 1)` is used, \
    where nmax is the total number of cpu(s) of the system (retrieved by \
    `multiprocessing.cpu_count()`)

    Note: if `nproc=None`, `nproc=-1` is used.

    See function :func:`krige_node_attribute` for details.

    Important
    ---------
    To use multiprocessing properly, use the method 'fork' (this should be set explicitly 
    from python 3.14, because it's not the default); if needed, at the beginning of your script, 
    add the following lines:
    
    >>> import multiprocessing
    >>> multiprocessing.set_start_method("fork", force=True)
    """
    if update_graph:
        # Set node attribute names for output
        if kriging_est_node_attr is not None:
            if not isinstance(kriging_est_node_attr, str):
                raise ValueError('`kriging_est_node_attr` must be a string (node attribute name)')
        else:
            kriging_est_node_attr = f'{node_attr}_krig_est'

        if kriging_std_node_attr is not None:
            if not isinstance(kriging_std_node_attr, str):
                raise ValueError('`kriging_std_node_attr` must be a string (node attribute name)')
        else:
            kriging_std_node_attr = f'{node_attr}_krig_std'

    # Number of graph nodes
    n_nodes = G.number_of_nodes()

    # Set number of process(es): nproc
    if nproc is None:
        nproc = -1
    
    if nproc <= 0:
        nproc = max(min(multiprocessing.cpu_count() + nproc, n_nodes), 1)
    else:
        nproc_tmp = nproc
        nproc = max(min(int(nproc), n_nodes), 1)
        if verbose > 0 and nproc != nproc_tmp:
            print(f'Number of processes has been changed (now: nproc={nproc})')

    # Set index for distributing nodes
    q, r = np.divmod(n_nodes, nproc)
    ids_proc = [i*q + min(i, r) for i in range(nproc+1)]

    if verbose > 0:
        print(f'Running `krige_node_attribute` on {nproc} processes...')

    # Set pool of nproc workers
    pool = multiprocessing.Pool(nproc)
    out_pool = []
    for i in range(nproc):
        # Set i-th process
        args = (G, cov_fun, node_attr)
        kwargs = dict(
                    err_std=err_std,
                    edge_length_attr=edge_length_attr, 
                    method=method,
                    mean=mean,
                    var=var,
                    neighbors_on_same_branch_only=neighbors_on_same_branch_only,
                    branches=branches,
                    use_unique_neighborhood=use_unique_neighborhood,
                    searchRadius=searchRadius, 
                    nneighborMax=nneighborMax,
                    update_graph=False, # do not update graph if multiprocessing is enabled
                    kriging_est_node_attr=kriging_est_node_attr,
                    kriging_std_node_attr=kriging_std_node_attr,
                    i0=ids_proc[i],
                    i1=ids_proc[i+1], 
                    pid=i,
                    verbose=verbose*(i==0))
        out_pool.append(pool.apply_async(krige_node_attribute, args=args, kwds=kwargs))

    # Properly end working process
    pool.close() # Prevents any more tasks from being submitted to the pool,
    pool.join()  # then, wait for the worker processes to exit.

    # Get result from each process
    out = [w.get() for w in out_pool]
    if np.any([x is None for x in out]):
        err_msg = f'`krige_node_attribute_mp`: an error occured on a process (worker)'
        raise ValueError(err_msg)

    # Gather dictionaries of all processes
    krig_est_dict = {}
    krig_std_dict = {}
    for krig_est_dict_pid_i, krig_std_dict_pid_i in out:
        krig_est_dict.update(krig_est_dict_pid_i)
        krig_std_dict.update(krig_std_dict_pid_i)

    if update_graph:
        # Set node attributes (output)
        nx.set_node_attributes(G, krig_est_dict, kriging_est_node_attr)
        nx.set_node_attributes(G, krig_std_dict, kriging_std_node_attr)
    
    return krig_est_dict, krig_std_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def sgs_node_attribute(
        G,
        cov_fun,
        node_attr,
        err_std=0.0,
        edge_length_attr=None,
        method=None,
        mean=None,
        var=None,
        neighbors_on_same_branch_only=False,
        branches=None,
        searchRadius=None,
        nneighborMax=12,
        nreal=1,
        seed=None,
        update_graph=True,
        sgs_node_attr=None,
        pid=None,
        verbose=1):
    """
    Performs Sequential Gaussian Simulation (SGS) of a node attribute on a graph.

    Parameters
    ----------
    G : networkx.Graph
        input graph

    cov_fun : function
        model covariance function in 1D, that returns the covariance value for a given distance between two nodes; 
        this function should be vectorized, i.e. it can be applied to an array of distances and should return an array 
        of covariance values of the same shape

    node_attr : str
        name of the node attribute to be simulated

    err_std : float, or str, default : 0.0
        standard deviation of error (zero-mean Gaussian of given std):

        - if float: the same error std is used for data at any graph node
        - if str: name of the node attribute of the error std

    edge_length_attr : str, optional
        name of the edge attribute for length (used to compute the distance between
        nodes);
        by default (`None`): the edges have a length of one

    method : str {'simple_kriging', 'ordinary_kriging'}, optional
        type of kriging; 
        by default (`None`): the method is set to 'ordinary_kriging' if `mean` is `None`, 
        otherwise it is set to 'simple_kriging';

        notes:

        - if `method='simple_kriging'` and `mean` is `None`, then `mean` is set to the mean of \
        the known values of the node attribute `node_attr` \
        (and simple kriging is performed with this mean value)
        - if `method='ordinary_kriging'`, the parameters `mean` and `var` must be set to `None` \
        (and ordinary kriging is performed)

    mean : float, or str, optional
        kriging mean value:

        - if float: the value is used at all graph nodes; 
        - if str: name of the node attribute for the mean 
        
        by default (`None`), the mean of the known values of the node attribute `node_attr` is used
        
    var : float, or str, optional
        kriging variance value :
        - if float: the value is used at all graph nodes; 
        - if str: name of the node attribute for the variance 
        
    neighbors_on_same_branch_only : bool, default: False
        - if `True`: only neighbors on the branch of the simulated graph node are used
        - if `False`: neighbors everywhere in the graph are used

        note: `neighbors_on_same_branch_only=True` requires `branches` (see below)

    branches : list, optional
        list of branches, required if `neighbors_on_same_branch_only=True`;
        each element (branch) is a list of node labels, typically `branches=kg.branches`
        should be used, where `kg` is the parent `KGraph` of `G`

    searchRadius : float, optional
        if specified, i.e. not `None`: search radius, i.e. 
        the data at graph node at distance to the estimated graph node greater 
        than `searchRadius` are not taken into account in the kriging system;
        can be set to e.g. 1.2 times the range of the covariance function `cov_fun`

    nneighborMax : int, default: 12
        maximal number of neighbors (data at graph nodes) taken into account in the
        kriging system; the data at graph nodes the closest to the estimated graph node are
        taken into account;
        note: if `nneighborMax=None` or `nneighborMax<0`, then `nneighborMax` is
        set to the number of graph nodes with informed data

    nreal : int, default: 1
        number of realization(s)

    seed : int, optional
        seed for initializing random number generator

    update_graph : bool, default True
        - if `True`: the simulations (realizations) are set as a node attribute (named \
        `sgs_node_attr` (see below))
        - if `False`: the graph is not updated (`sgs_node_attr` is not used)

    sgs_node_attr : str, optional
        name of the node attribute in output for simulation;
        by default (`None`),  the name `node_attr` + '_sgs' is used;
        the values of the this output node attributes are lists of length `nreal`
        containing all the realizations

    pid : int, optional
        process id of the caller (used with multiprocessing)
    
    verbose : int, default: 1
        verbose mode, higher implies more printing (info)

    Returns
    -------
    sgs : dict
        dictionary with node labels as keys and simulations (realizations) as values;
        each value is a list of length `nreal` containing all the realizations
    """
    if verbose > 0:
        if pid is not None:
            pid_str = f'[pid={pid}] '
        else:
            pid_str = ''

    # Check cov_fun
    if not callable(cov_fun):
        raise ValueError(f'{pid_str}`cov_fun` must be a callable (covariance function)')

    # Check node attribute
    if node_attr not in kn.utils.get_node_attribute_names(G):
        raise ValueError(f'{pid_str}{node_attr} is not a node attribute')

    # Check edge length attribute
    if edge_length_attr is not None and edge_length_attr not in kn.utils.get_edge_attribute_names(G):
        raise ValueError(f'{pid_str}{edge_length_attr} is not an edge attribute')

    # Check neighbors_on_same_branch_only
    if neighbors_on_same_branch_only:
        if branches is None:
            raise ValueError(f'{pid_str}`branches` is required with `neighbors_on_same_branch_only=True`')

    # # Set dictionary to convert node label (id) to node index, and vice versa
    # node_label2index = {u:i for i, u in enumerate(G.nodes())}
    # #node_index2label = {i:u for i, u in enumerate(G.nodes())}

    if update_graph:
        # Set node attribute name for output
        if sgs_node_attr is not None:
            if not isinstance(sgs_node_attr, str):
                raise ValueError(f'{pid_str}`sgs_node_attr` must be a string (node attribute name)')
        else:
            sgs_node_attr = f'{node_attr}_sgs'

    # Get the dictionary of node attribute (property) to be kriged
    prop_dict = nx.get_node_attributes(G, node_attr)
    if len(prop_dict) == 0:
        raise ValueError(f'{pid_str}No value for specified node attribute ({node_attr})')

    v_first = np.asarray(list(prop_dict.values())[0]) # first value entry as array
    if v_first.ndim > 0:
        raise ValueError(f'{pid_str}Value of the specified attribute should by a scalar')

    # - set nan at uninformed nodes
    prop_dict = nx.get_node_attributes(G, node_attr, default=np.nan)

    # Covariance function and value at 0
    # cov0 = cov_fun(np.array([0.]))[0] # covariance function at origin (lag=0)
    cov0 = cov_fun(0.0) # covariance function at origin (lag=0)

    # Compute default mean value    
    tmp = np.asarray(list(prop_dict.values()))
    if np.isnan(tmp).all():
        mean_default = 0.0
    else:
        # Set mean of data values
        mean_default = np.nanmean(tmp)
    
    # Method
    if method is None:
        if mean is not None:
            method = 'simple_kriging'
        else:
            method = 'ordinary_kriging'

    # Method and mean, var
    if method == 'simple_kriging':
        ordinary_kriging = False
        # Set / get the dictionary of mean kriging values
        if mean is not None:
            if isinstance(mean, float) or isinstance(mean, int):
                mean_dict = {u: float(mean) for u in G.nodes()}

            elif isinstance(mean, str):
                mean_dict = nx.get_node_attributes(G, mean, default=np.nan)
                if np.isnan(np.asarray(list(mean_dict.values()))).any():
                    raise ValueError(f'{pid_str}Specified mean is not defined at all graph nodes')
            
            else:
                raise ValueError(f'{pid_str}Specified mean is not valid')

        else:
            mean_dict = {u: mean_default for u in G.nodes()}
    
        if var is not None:
            # Set / get the dictionary of "variance update"
            if isinstance(var, float) or isinstance(var, int):
                tmp = np.sqrt(var/cov0)
                var_update_dict = {u:tmp for u in G.nodes()}

            elif isinstance(var, str):
                var_update_dict = nx.get_node_attributes(G, var, default=np.nan)
                if np.isnan(np.asarray(list(var_update_dict.values()))).any():
                    raise ValueError(f'{pid_str}Specified var is not defined at all graph nodes')

                var_update_dict = {k: np.sqrt(v/cov0) for k, v in var_update_dict.items()}

            else:
                raise ValueError(f'{pid_str}Specified var is not valid')

    elif method == 'ordinary_kriging':
        if mean is not None or var is not None:
            raise ValueError(f"{pid_str}With `method='ordinary_kriging'`, `mean` and `var` must be `None`")
 
        ordinary_kriging = True
        # mean, var = None, None

    else:
        raise ValueError(f'{pid_str}`method` ({method}) unknown')

    # List of data node labels / index
    data_node_labels = [u for u, v in prop_dict.items() if not np.isnan(v)]

    # Number of data nodes 
    n = len(data_node_labels)

    # Get the dictionary of error variance
    # - initialize
    err_var_dict = {u:0.0 for u in G.nodes()}
    
    if err_std is None:
        err_std = 0.0

    if isinstance(err_std, float) or isinstance(err_std, int):
        err_var = err_std**2
        for u in data_node_labels:
            err_var_dict[u] = err_var 
            
    elif isinstance(err_std, str):
        tmp = nx.get_node_attributes(G, err_std)
        if np.any(np.asarray([u not in tmp.keys() for u in data_node_labels])):
            raise ValueError(f'{pid_str}Specified error std is must be defined at all data nodes')
        
        for u in data_node_labels:
            err_var_dict[u] = tmp[u]**2 

    # Number of nodes in the graph
    n_nodes = G.number_of_nodes()

    # Limited search neighborhood

    # Set dmax (search radius)
    if searchRadius is not None:
        if searchRadius <= 0.0:
            raise ValueError(f'{pid_str}`searchRadius` not valid (negative)')

    dmax = searchRadius

    if nneighborMax is None or nneighborMax < 0:
        raise ValueError(f'{pid_str}`nneigbhorMax` not valid')

    # Initialize kriging matrix, second member and property values at neigbhors
    mat = np.ones((nneighborMax+1, nneighborMax+1))
    b = np.ones(nneighborMax+1) 
    prop_val = np.ones(nneighborMax)

    # Initialize the dictionary of sgs
    sgs_all_dict = {u:[] for u in G.nodes()}

    if seed is None:
        seed = np.random.randint(1, 1000000)
    seed = int(seed)

    if verbose > 0:
        progress_old = 0

    for ireal in range(nreal):
        # Initialize random number generator
        np.random.seed(seed+ireal)
        # sel_dict = {u:False for u in G.nodes()}
        # for u in data_node_labels:
        #     sel_dict[u] = True
        err_var_curr_dict = err_var_dict.copy()
        sgs_dict = {u:np.nan for u in G.nodes()}
        for u in data_node_labels:
            sgs_dict[u] = prop_dict[u]

        for k, u in enumerate(G.nodes()):
            if verbose > 0:
                progress = int((k+ireal*n_nodes)/(nreal*n_nodes)*100.0)
                if progress > progress_old:
                    print(f'{pid_str}SGS: {progress:3d}% ({ireal:3d} realizations done of {nreal})')
                    progress_old = progress
            
            # if u in data_node_labels and err_var_curr_dict[u] == 0.0:
            if not np.isnan(sgs_dict[u]) and err_var_curr_dict[u] == 0.0:
                continue

            length_dict = nx.single_source_dijkstra_path_length(G, u, cutoff=dmax, weight=edge_length_attr)
            length_keys_list = list(length_dict.keys())
            ind = np.argsort(np.asarray(list(length_dict.values())))
            neighbor_labels = []
            nn = 0

            if neighbors_on_same_branch_only:
                # Get branch id
                br_ids = G.nodes[u]['branch_ids_list']

                for i in ind:
                    ui = length_keys_list[i]
                    if not np.isnan(prop_dict[ui]) and np.any(np.asarray([ui in branches[id] for id in br_ids])):
                        prop_val[nn] = prop_dict[ui]
                        b[nn] = cov_fun(length_dict[ui])
                        neighbor_labels.append(ui)
                        nn = nn+1
                        if nn >= nneighborMax:
                            break

            else:
                for i in ind:
                    ui = length_keys_list[i]
                    if not np.isnan(sgs_dict[ui]):
                        prop_val[nn] = sgs_dict[ui]
                        b[nn] = cov_fun(length_dict[ui])
                        neighbor_labels.append(ui)
                        nn = nn+1
                        if nn >= nneighborMax:
                            break

            if nn == 0:
                # Mean and std (by kriging)
                if mean is not None:
                    # simple kriging
                    mu = mean_dict[u]
                else:
                    # ordinary kriging
                    mu = mean_default

                std = float(np.sqrt(cov0))
                if var is not None:
                    std = var_update_dict[u] * std
            else:                
                for i in range(nn-1):
                    ui = neighbor_labels[i]
                    for j in range(i+1, nn):
                        uj = neighbor_labels[j]
                        h = nx.dijkstra_path_length(G, source=ui, target=uj, weight=edge_length_attr)
                        # h = nx.shortest_path_length(G, source=ui, target=uj, weight=edge_length_attr, method='dijkstra')
                        cov_h = cov_fun(h)
                        mat[i, j] = cov_h
                        mat[j, i] = cov_h
                    
                    mat[i, i] = cov0 + err_var_dict[ui]
                
                mat[nn-1, nn-1] = cov0 + err_var_dict[neighbor_labels[nn-1]]

                if ordinary_kriging:
                    nmat = nn+1
                    mat[nn, :] = 1.0
                    mat[:, nn] = 1.0
                    mat[nn, nn] = 0.0
                    b[nn] = 1.0
                
                else:
                    nmat = nn

                # Solve kriging system
                w = np.linalg.solve(mat[:nmat, :nmat], b[:nmat]) # w: vector of dimension nmat

                # Mean and std (by kriging)
                if mean is not None:
                    # simple kriging
                    std = float(np.sqrt(np.maximum(0.0, cov0 - b[:nmat].dot(w))))
                    if var is not None:
                        mu = float(mean_dict[u] + var_update_dict[u] * (np.asarray([1.0/var_update_dict[ui] for ui in neighbor_labels])*(prop_val[:nn] - np.asarray([mean_dict[ui] for ui in neighbor_labels]))).dot(w))
                        std = var_update_dict[u] * std
                    else:
                        mu = float(mean_dict[u] + (prop_val[:nn] - np.asarray([mean_dict[ui] for ui in neighbor_labels])).dot(w))
                else:
                    # ordinary kriging
                    mu = float(prop_val[:nn].dot(w[:nn]))
                    std = float(np.sqrt(np.maximum(0.0, cov0 - b[:nmat].dot(w))))
        
            # Draw value in N(mu, std^2)
            sgs_dict[u] = np.random.normal(loc=mu, scale=std)
            err_var_curr_dict[u] = 0.0 # now the location is simulated, no more error taken into account
            
        # Store k-th realization
        for u in G.nodes():
            sgs_all_dict[u].append(sgs_dict[u])

    if verbose > 0:
        progress = 100
        if progress > progress_old:
            print(f'{pid_str}SGS: {progress:3d}% ({nreal:3d} realizations done of {nreal})')
            progress_old = progress

    if update_graph:
        # Set node attributes (output)
        nx.set_node_attributes(G, sgs_all_dict, sgs_node_attr)
    
    return sgs_all_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def sgs_node_attribute_mp(
        G,
        cov_fun,
        node_attr,
        err_std=0.0,
        edge_length_attr=None,
        method='ordinary_kriging',
        mean=None,
        var=None,
        neighbors_on_same_branch_only=False,
        branches=None,
        searchRadius=None,
        nneighborMax=12,
        nreal=1,
        seed=None,
        update_graph=True,
        sgs_node_attr=None,
        nproc=-1,
        verbose=1):
    """
    Computes the same as the function :func:`sgs_node_attribute`, using multiprocessing.

    All the parameters except `nproc` are the same as those of the function
    :func:`sgs_node_attribute`.

    This function launches parallel processes [parallel calls of the
    function :func:`sgs_node_attribute`]; the set of realizations (specified by `nreal`) is
    distributed in a balanced way over the processes.

    The number of processes used (in parallel) is determined by the parameter `nproc` 
    (int, default: -1); a negative number (or zero), -n <= 0, can be specified 
    to use the total number of cpu(s) of the system except n; `nproc` is finally
    at maximum equal to `nreal` but at least 1 by applying:
        
    - if `nproc >= 1`, then `nproc = max(min(nproc, nreal), 1)` is used
    - if `nproc = -n <= 0`, then `nproc = max(min(nmax-n, nreal), 1)` is used, \
    where nmax is the total number of cpu(s) of the system (retrieved by \
    `multiprocessing.cpu_count()`)

    Note: if `nproc=None`, `nproc=-1` is used.

    Note: specifying a `seed` guarantees reproducible results whatever the number
    of processes used.

    See function :func:`sgs_node_attribute` for details.

    Important
    ---------
    To use multiprocessing properly, use the method 'fork' (this should be set explicitly 
    from python 3.14, because it's not the default); if needed, at the beginning of your script, 
    add the following lines:
    
    >>> import multiprocessing
    >>> multiprocessing.set_start_method("fork", force=True)
    """
    if update_graph:
        # Set node attribute name for output
        if sgs_node_attr is not None:
            if not isinstance(sgs_node_attr, str):
                raise ValueError(f'`sgs_node_attr` must be a string (node attribute name)')
        else:
            sgs_node_attr = f'{node_attr}_sgs'

    # Set number of process(es): nproc
    if nproc is None:
        nproc = -1
    
    if nproc <= 0:
        nproc = max(min(multiprocessing.cpu_count() + nproc, nreal), 1)
    else:
        nproc_tmp = nproc
        nproc = max(min(int(nproc), nreal), 1)
        if verbose > 0 and nproc != nproc_tmp:
            print(f'Number of processes has been changed (now: nproc={nproc})')
    
    # Set index for distributing realizations
    q, r = np.divmod(nreal, nproc)
    ids_proc = [i*q + min(i, r) for i in range(nproc+1)]

    if verbose > 0:
        print(f'Running `sgs_node_attr` on {nproc} processes...')

    # Set seed (base)
    if seed is None:
        seed = np.random.randint(1, 1000000)
    seed = int(seed)

    # Set pool of nproc workers
    pool = multiprocessing.Pool(nproc)
    out_pool = []
    for i in range(nproc):
        # Set i-th process
        args = (G, cov_fun, node_attr)
        kwargs = dict(
                    err_std=err_std,
                    edge_length_attr=edge_length_attr,
                    method=method,
                    mean=mean,
                    var=var,
                    neighbors_on_same_branch_only=neighbors_on_same_branch_only,
                    branches=branches,
                    searchRadius=searchRadius,
                    nneighborMax=nneighborMax,
                    nreal=ids_proc[i+1]-ids_proc[i], 
                    seed=seed+ids_proc[i],
                    update_graph=False, # do not update graph if multiprocessing is enabled
                    sgs_node_attr=sgs_node_attr,
                    pid=i,
                    verbose=verbose*(i==0))
        out_pool.append(pool.apply_async(sgs_node_attribute, args=args, kwds=kwargs))

    # Properly end working process
    pool.close() # Prevents any more tasks from being submitted to the pool,
    pool.join()  # then, wait for the worker processes to exit.

    # Get result from each process
    out = [w.get() for w in out_pool]
    if np.any([x is None for x in out]):
        err_msg = f'`sgs_node_attribute_mp`: an error occured on a process (worker)'
        raise ValueError(err_msg)

    # Gather dictionaries of all processes
    sgs_all_dict = {u:[] for u in G.nodes()}
    for sgs_all_dict_pid_i in out:
        for u in G.nodes():
            sgs_all_dict[u].extend(sgs_all_dict_pid_i[u])

    if update_graph:
        # Set node attributes (output)
        nx.set_node_attributes(G, sgs_all_dict, sgs_node_attr)
    
    return sgs_all_dict
# ----------------------------------------------------------------------------
