"""
Module `_tools.random_walk`
---------------------------

The module `_tools.random_walk` is accessible as `tools`. It contains functions
related to random walks in a graph.
"""

import numpy as np
import networkx as nx
import scipy
import matplotlib.pyplot as plt
import time

import karstnet as kn


# =============================================================================
# Random walks on graphs
# =============================================================================

# ----------------------------------------------------------------------------
def graph_random_walk(
            G, 
            u0, 
            nsteps, 
            edge_weight=None, 
            seed=None):
    """
    Performs a random walk.

    The random walk starts at node `u0` and `nsteps` steps are done.
    At each step, the walker randomly chooses an edge from the currently
    visited node, the probability distribution is proportional to the 
    edge weights (all the same if not given).

    Parameters
    ----------
    G : networkx.Graph
        graph
    
    u0 : node key
        starting node in `G`
    
    nsteps : int
        number of time steps
    
    edge_weight : str, optional
        name of the edge attribute used as weight (probability to choose 
        an edge is proportional to its weight);
        by default (`None`) : all edges have a weight of 1

    seed : int, optional
        seed number for initializing the random number generator
    
    Returns
    -------
    rw : list of nodes
        list of nodes (labels) of length `nstep+1`, the random walk
    """
    if seed is not None:
        np.random.seed(seed)

    rw = [u0]
    u = u0

    r = np.random.random(nsteps)

    if edge_weight is None:
        for i in range(nsteps):
            neigh = [v for v in G.neighbors(u)]
            u = neigh[int(len(neigh)*r[i])]
            rw.append(u)

    else:
        for i in range(nsteps):
            neigh = [v for v in G.neighbors(u)]
            p = np.asarray([G.edges[u, v][edge_weight] for v in neigh]).cumsum()
            p = p / p[-1]
            u = neigh[np.where(r[i] < p)[0][0]]
            rw.append(u)

    return rw
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_random_walk_square_distance(
            G, 
            nrw, 
            nsteps, 
            edge_weight=None, 
            pos_attr='pos',
            u0=None, 
            seed=None,
            return_full_array=False,
            verbose=0):
    """
    Computes the mean and square distance after each time step, for several random walks.

    A total of `nrw` random walks of `nsteps` are performed, each one starts at node `u0` 
    if given or at a random node otherwise and the mean of Euclidean square distance from 
    the starting node, after each time step, is computed. At each step, the walker randomly 
    chooses an edge from the currently visited node, the probability distribution is 
    proportional to the edge weights (all the same if not given).

    Parameters
    ----------
    G : networkx.Graph
        graph
    
    nrw : int
        number of random walks

    nsteps : int
        number of time steps
    
    edge_weight : str, optional
        name of the edge attribute used as weight (probability to choose 
        an edge is proportional to its weight);
        by default (`None`) : all edges have a weight of 1

    pos_attr : str, default: 'pos'
        name of the attribute attached to nodes defining the position as a 
        sequence of 2 or 3 floats (used to compute distances)
    
    u0 : node key, optional
        starting node in `G` for all random walks;
        by default (`None`) a new node is randomly selected for every random walk

    seed : int, optional
        seed number for initializing the random number generator
    
    return_full_array : bool, default: False
        if `True`, the full array of shape `(nrw, nsteps)` of the 
        square distances from the starting node, after each time step, 
        of every random walk is returned.

    verbose : int, default: 0
        verbose mode, larger value implies more info printed

    Returns
    -------
    rw_square_dist_mean : 1d-array of floats of shape `(nsteps,)`
        mean square distance from the starting node, computed over all random 
        walks
    
    rw_square_dist : 2d-array of floats of shape `(nrw, nsteps)`, optional
        returned if `return_full_array=True`: square distances from the 
        starting node, after each time step, of every random walk
    """

    node_pos = {k:np.asarray(v) for k, v in nx.get_node_attributes(G, pos_attr).items()}

    if seed is not None:
        np.random.seed(seed)

    if u0 is None:
        node_list = list(node_pos.keys())
        ind = (len(node_list)*np.random.random(nrw)).astype('int')
        start_node_list = [node_list[i] for i in ind]
    else:
        start_node_list = nrw*[u0]

    rw_square_dist = np.zeros((nrw, nsteps))

    if verbose > 0:
        progress_old = 0
        progress = -1

    for k in range(nrw):
        if verbose > 0:
            progress = int(100*k/nrw)
            if progress > progress_old:
                print(f'Progress: {progress:3d}% ({k} random walk(s) of {nrw})')
                progress_old = progress

        u = start_node_list[k]
        pos_start = node_pos[u]
        rw = graph_random_walk(G, u, nsteps, edge_weight=edge_weight, seed=None)
        rw_square_dist[k] = np.sum((np.asarray([node_pos[v] for v in rw[1:]]) - pos_start)**2, axis=1)
    
    if verbose > 0:
        progress = 100
        print(f'Progress: {progress:3d}%')

    rw_square_dist_mean = rw_square_dist.mean(axis=0)

    if return_full_array:
        return rw_square_dist_mean, rw_square_dist

    return rw_square_dist_mean
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_random_walk_escape_time(
            G, 
            nrw, 
            dist, 
            nsteps_max=100000,
            edge_weight=None, 
            pos_attr='pos',
            u0=None, 
            seed=None,
            check_dist=False,
            verbose=0):
    """
    Computes the exit time for a random walk to escape an area, for several random walks.

    A total of `nrw` random walks are performed, each one starts at node `u0` 
    if given or at a random node otherwise and the walker stops as soon as the Euclidean
    distance between the currently visited node and the starting node is greater 
    than the given distance `dist`. At each step, the walker randomly chooses an edge 
    from the currently visited node, the probability distribution is proportional to the 
    edge weights (all the same if not given).

    Parameters
    ----------
    G : networkx.Graph
        graph
    
    nrw : int
        number of random walks

    dist : float (positive)
        limit distance, the walker stops as soon as the distance 
        from the starting node is greater than `dist`
    
    nsteps_max : int, default: 100000
        maximal number of time steps

    edge_weight : str, optional
        name of the edge attribute used as weight (probability to choose 
        an edge is proportional to its weight);
        by default (`None`) : all edges have a weight of 1

    pos_attr : str, default: 'pos'
        name of the attribute attached to nodes defining the position as a 
        sequence of 2 or 3 floats (used to compute distances)
    
    u0 : node key, optional
        starting node in `G` for all random walks;
        by default (`None`) a new node is randomly selected for every random walk

    seed : int, optional
        seed number for initializing the random number generator
    
    check_dist : bool, default: False
        if `True`, a check is done about the distance `dist`: if it is larger 
        than or equal to the half of the outbox diagonal (including the graph)
        then an error is raised, in order to avoid no escape within the 
        `nsteps_max` steps.

    verbose : int, default: 0
        verbose mode, larger value implies more info printed

    Returns
    -------
    escape_time_step : 1d-array of ints of shape `(nrw,)`
        first time step of escape, for each random walk
    """

    node_pos = {k:np.asarray(v) for k, v in nx.get_node_attributes(G, pos_attr).items()}

    if check_dist:
        # Check that dist < outbox_diagonal / 2
        G_outbox_diagonal = kn.utils.outbox_diagonal(G, pos_attr=pos_attr)
        if dist >= 0.5*G_outbox_diagonal:
            raise ValueError(f'`dist` should be smaller than half of outbox diagonal [outbox diagonal = {G_outbox_diagonal:.3g}]')
        
        # # Check that dist < d/2, where d is the maximal distance between any pair of nodes
        # all_pos = np.asarray(list(node_pos.values()))
        # d = np.asarray([np.sum((all_pos[i+1:,:] - all_pos[i])**2, axis=1).max() for i in range(all_pos.shape[0]-1)]).max()
        # d = np.sqrt(d)
        # if dist >= 0.5*d:
        #     raise ValueError(f"`dist` should be smaller than half of maximal distance between two nodes [max(d(u,v))={d:.3g}]")

    if seed is not None:
        np.random.seed(seed)

    if u0 is None:
        node_list = list(node_pos.keys())
        ind = (len(node_list)*np.random.random(nrw)).astype('int')
        start_node_list = [node_list[i] for i in ind]
    else:
        start_node_list = nrw*[u0]

    dist2 = dist**2
    escape_time_step = np.full((nrw,), np.nan)

    if verbose > 0:
        progress_old = 0
        progress = -1

    if edge_weight is None:
        for k in range(nrw):
            if verbose > 0:
                progress = int(100*k/nrw)
                if progress > progress_old:
                    print(f'Progress: {progress:3d}% ({k} random walk(s) of {nrw})')
                    progress_old = progress

            r = np.random.random(nsteps_max)
            u = start_node_list[k]
            pos_start = node_pos[u]

            for i in range(nsteps_max):
                neigh = [v for v in G.neighbors(u)]
                u = neigh[int(len(neigh)*r[i])]

                if np.sum((node_pos[u] - pos_start)**2) > dist2:
                    escape_time_step[k] = i+1
                    break

    else:
        for k in range(nrw):
            if verbose > 0:
                progress = int(100*k/nrw)
                if progress > progress_old:
                    print(f'Progress: {progress:3d}% ({k} random walk(s) of {nrw})')
                    progress_old = progress

            r = np.random.random(nsteps_max)
            u = start_node_list[k]
            pos_start = node_pos[u]

            for i in range(nsteps_max):
                neigh = [v for v in G.neighbors(u)]
                p = np.asarray([G.edges[u, v][edge_weight] for v in neigh]).cumsum()
                p = p / p[-1]
                u = neigh[np.where(r[i] < p)[0][0]]

                if np.sum((node_pos[u] - pos_start)**2) > dist2:
                    escape_time_step[k] = i+1
                    break

    if verbose > 0:
        progress = 100
        print(f'Progress: {progress:3d}%')
 
    return escape_time_step
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_random_walk_dimension(
        G,
        nrw,
        nsteps=None,
        nsteps_max=10000,
        edge_weight=None,
        pos_attr='pos',
        u0=None, 
        data_points_removed_first_fraction=0.33,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        return_poly_fit_params=True,
        return_poly_fit_params_cov=True,
        return_index_used_for_fit=True,
        return_rw_square_dist_mean=True,
        return_rw_square_dist_full=False,
        seed=None,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True):
    """
    Computes the random walk dimension of a graph.

    This function performs several random walks in a graph, and retrieves
    the mean square distance from the strating node after each time step;
    at each step, the walker randomly chooses an edge from the currently visited 
    node, the probability distribution is proportional to the edge weights 
    (all the same if not given); then, assuming the relationship
    
    .. math::
        R^2 \\propto t^{2/d_{rw}}
    
    where :math:`R^2` is the mean Euclidean square distance travelled, and
    :math:`t` the numnber of time steps, the random walk dimension (also 
    called random walk exponent or fractral dimension of the random walk),
    :math:`d_{rw}` is obtained by fitting a line on the log-log plot of 
    :math:`R^2` as function of :math:`t`.
    
    Parameters
    ----------
    G : networkx.Graph
        graph
 
    nrw : int
        number of random walks
        
    nsteps : int, optional
        number of time steps for every random walk;
        by default (`None`): `nsteps` is set to the outbox diagonal 
        (including the graph) divided by mean edge length
            
    nsteps_max : int, default: 100000
        maximal number of time steps `nsteps` is set to `nsteps_max`if
        `nsteps` was greater

    edge_weight : str, optional
        name of the edge attribute used as weight (probability to choose 
        an edge is proportional to its weight);
        by default (`None`) : all edges have a weight of 1

    pos_attr : str, default: 'pos'
        name of the attribute attached to nodes defining the position as a 
        sequence of 2 or 3 floats (used to compute distances)
    
    u0 : node key, optional
        starting node in `G` for all random walks;
        by default (`None`) a new node is randomly selected for every random walk

    data_points_removed_first_fraction : float, default : 0.33
        see `data_points_removed_last_fraction`

    data_points_removed_last_fraction : float, default : 0.0
        `data_points_removed_first_fraction` and `data_points_removed_last_fraction` are
        positive numbers in (0, 1); sequences of time steps and mean square distances
        constitute the data points; 
        the fraction `data_points_removed_first_fraction`, resp.
        `data_points_removed_last_fraction`, at the beginning, resp. end, of the
        data points are removed before doing the fit (line on the log-log plot);
        this allows to deal with the "extreme" data points

    confidence_level : float, default: 0.95
        confidence level, float in the interval (0, 1), to compute the 
        uncertainty for the line fitting (and for the random walk dimension)

    return_poly_fit_params : bool, default: True
        if `True`, the array (shape (2, )) of parameters of the fitted 
        polynom (line) is returned

    return_poly_fit_params_cov : bool, default: True
        if `True`, the array (shape (2, 2)) of parameters covariance of the 
        fitted polynom (line) is returned
    
    return_index_used_for_fit: bool, default: True
        if `True`, the starting (included) and ending (excluded) indices of the sequence 
        of data points used for fitting is returned
    
    return_rw_square_dist_mean : bool, default: True
        if `True`, the array of mean square distance is returned
        (mean over all random walks, for each time step)

    return_rw_square_dist_full : bool, default: False
        if `True`, the full array of square distances is returned
        (array of shape `(nrw, nsteps)`)

    seed : int, optional
        seed number for initializing the random number generator

    verbose : int, default: 1
        verbose mode, larger value implies more info printed

    make_plot : bool, default: True
        indicates if the plot of the data points and fitting curve is displayed 
        (in the current figure axis)

    plot_in_log_scale : bool, default: True
        used if `make_plot=True`, indicates if the plot is in log-log scale
        (along x- and y-axes)

    Returns
    -------
    out_dict : dict
        dictionary with the following keys / values:
        
        - drw : float
            random walk dimension
    
        - drw_lim_min : float
            lower limit for random walk dimension, provided from the 
            uncertainty on the slope of the fitted line (where a confidence 
            interval at a confidence level `confidence_level` derived from 
            Gaussian distribution is used)
    
        - drw_lim_max : float
            upper limit for random walk dimension, provided from the 
            uncertainty on the slope of the fitted line (where a confidence 
            interval at a confidence level `confidence_level` derived from 
            Gaussian distribution is used)

        - confidence_level : float
            confidence level used to compute the uncertainty for the line fitting 
            
        - poly_fit_params : array of shape (2, ), optional
            returned if `return_poly_fit_params=True`:
            array of parameters of the fitted polynom (line); in particular:
            `drw = 2.0 / poly_fit_params[0]`

        - poly_fit_params_cov : array of shape (2, 2), optional
            returned if `return_poly_fit_params_cov=True`:
            array (shape (2, 2)) of parameters covariance of the fitted polynom 
            (line); in particular: with
            `delta = scipy.stats.norm.ppf((1+confidence_level)/2) * np.sqrt(poly_fit_params_cov[0, 0])`
            `2.0 / drw +/- delta` gives the interval around the slope of the
            fitted line
        
        - index_used_for_fit : list of two ints, optional
            returned if `return_index_used_for_fit=True`:
            starting (included) index and ending (excluded) index of the sequence of
            data points used for fitting
        
        - rw_square_dist_mean : array of shape (nsteps,), optional
            returned if `return_rw_square_dist_mean=True`: 
            array of mean square distance over the random walks, 
            for each time steps from 1 to nsteps

        - rw_square_dist_full : array of shape (nrw, nsteps), optional
            returned if `return_rw_square_dist_full=True`: 
            the full array of square distances
    """
    if seed is not None:
        np.random.seed(seed)

    # Set nsteps
    if nsteps is None:
        if verbose > 0:
            print(f'Compute nsteps [outbox diagonal / mean edge length]')
        G_outbox_diagonal = kn.utils.outbox_diagonal(G, pos_attr=pos_attr)
        G_mean_edge_length = kn.utils.mean_edge_length(G, pos_attr=pos_attr)
        nsteps = int(G_outbox_diagonal/G_mean_edge_length)
    
    if nsteps > nsteps_max:
        if verbose > 0:
            print(f'WARNING `nsteps` ({nsteps}) too large, reduced to {nsteps_max}')
        nsteps = nsteps_max

    if verbose > 0:
        print(f'Do random walks ({nrw} random walks of {nsteps} time steps)')
    
    t1_all = time.time()
    out_rw = graph_random_walk_square_distance(
            G, nrw, nsteps,
            edge_weight=edge_weight, 
            pos_attr=pos_attr, 
            u0=u0, 
            seed=None, 
            return_full_array=return_rw_square_dist_full,
            verbose=verbose-1)

    if return_rw_square_dist_full:
        rw_square_dist_mean = out_rw[0]
        rw_square_dist_full = out_rw[1]
    else:
        rw_square_dist_mean = out_rw

    t2_all = time.time()
    if verbose > 0:
        print(f'Total elapsed time (random walks): {t2_all-t1_all:.2f} sec')

    if verbose > 0:
        print(f'Compute random walk dimension (line fitting on log-log plot of mean square distance as function of time step)')

    # Compute random walk dimension (line fitting on log-log plot of mean square distance as function of time step)
    # -------------------------------------------------------------------------------------------------------------
    # Data (all)
    x_all = np.arange(1, nsteps+1)
    y_all = rw_square_dist_mean

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get conductance exponent dOmega, and dOmega_delta
    if poly_fit_params is not None:
        slope = poly_fit_params[0]
        drw = 2.0 / slope
        fit_ok = True
    else:
        drw = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        # slope is defined (poly_fit_params is not None)
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        slope_delta = t * np.sqrt(poly_fit_params_cov[0, 0])
        drw_lim_min = 2.0 / (slope + slope_delta)
        drw_lim_max = 2.0 / (slope - slope_delta)
    else:
        drw_lim_min = np.nan
        drw_lim_max = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_random_walk_dimension(
            x_all, y_all, x, y, drw, drw_lim_min, drw_lim_max, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale)

    # Set output dictionary
    out_dict = {'drw': drw, 'drw_lim_min': drw_lim_min, 'drw_lim_max': drw_lim_max, 'confidence_level': confidence_level}

    if return_poly_fit_params:
        out_dict['poly_fit_params'] = poly_fit_params

    if return_poly_fit_params_cov:
        out_dict['poly_fit_params_cov'] = poly_fit_params_cov

    if return_index_used_for_fit:
        out_dict['index_used_for_fit'] = [n1, n2]

    if return_rw_square_dist_mean:
        out_dict['rw_square_dist_mean'] = rw_square_dist_mean

    if return_rw_square_dist_full:
        out_dict['rw_square_dist_full'] = rw_square_dist_full

    return out_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_random_walk_dimension_update(
        out_dict,
        data_points_removed_first_fraction=0.33,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True):
    """
    Updates the fit (power law) for the random walk dimension.

    It is assumed that the function `graph_random_walk_dimension` has 
    already been run, and that the output dictionary `out_dict` contains the
    key `rw_square_dist_mean`; 
    the fit is updated by changing the fractions of data points removed at the 
    beginning and end of the sequences of data points.

    See function `graph_random_walk_dimension` for details.

    Note: this function operates inplace on the `out_dict` dictionary (it is
    updated and returned).

    Parameters
    ----------
    out_dict : dict
        output dictionary of the function `graph_random_walk_dimension`;
        the dictionary should contain the key `rw_square_dist_mean`

    data_points_removed_first_fraction : float, default : 0.33
        see `data_points_removed_last_fraction`

    data_points_removed_last_fraction : float, default : 0.0
        `data_points_removed_first_fraction` and `data_points_removed_last_fraction` are
        positive numbers in (0, 1); sequences of time steps and mean square distances
        constitute the data points; 
        the fraction `data_points_removed_first_fraction`, resp.
        `data_points_removed_last_fraction`, at the beginning, resp. end, of the
        data points are removed before doing the fit (line on the log-log plot);
        this allows to deal with the "extreme" data points

    confidence_level : float, default: 0.95
        confidence level, float in the interval (0, 1), to compute the 
        uncertainty for the line fitting (and for the random walk dimension)

    verbose : int, default: 1
        verbose mode, larger value implies more info printed

    make_plot : bool, default: True
        indicates if the plot of the data points and fitting curve is displayed 
        (in the current figure axis)

    plot_in_log_scale : bool, default: True
        used if `make_plot=True`, indicates if the plot is in log-log scale
        (along x- and y-axes)

    Returns
    -------
    out_dict : dict
        updated output dictionary
    """
    if 'rw_square_dist_mean' not in out_dict.keys():
        raise ValueError('The input dictionary `out_dict` should contain the key `rw_square_dist_mean`')

    if verbose > 0:
        print(f'Compute random walk dimension (line fitting on log-log plot of mean square distance as function of time step)')

    # Compute random walk dimension (line fitting on log-log plot of mean square distance as function of time step)
    # -------------------------------------------------------------------------------------------------------------
    # Data (all)
    y_all = out_dict['rw_square_dist_mean']
    x_all = np.arange(1, len(y_all)+1)

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get conductance exponent dOmega, and dOmega_delta
    if poly_fit_params is not None:
        slope = poly_fit_params[0]
        drw = 2.0 / slope
        fit_ok = True
    else:
        drw = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        # slope is defined (poly_fit_params is not None)
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        slope_delta = t * np.sqrt(poly_fit_params_cov[0, 0])
        drw_lim_min = 2.0 / (slope + slope_delta)
        drw_lim_max = 2.0 / (slope - slope_delta)
    else:
        drw_lim_min = np.nan
        drw_lim_max = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_random_walk_dimension(
            x_all, y_all, x, y, drw, drw_lim_min, drw_lim_max, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale)

    # Update output dictionary
    out_dict['drw'] = drw
    out_dict['drw_lim_min'] = drw_lim_min
    out_dict['drw_lim_max'] = drw_lim_max
    out_dict['confidence_level'] = confidence_level

    if 'poly_fit_params' in out_dict.keys():
        out_dict['poly_fit_params'] = poly_fit_params

    if 'poly_fit_params_cov' in out_dict.keys():
        out_dict['poly_fit_params_cov'] = poly_fit_params_cov

    if 'index_used_for_fit' in out_dict.keys():
        out_dict['index_used_for_fit'] = [n1, n2]

    return out_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def plot_fit_random_walk_dimension(
        x_all,
        y_all,
        x,
        y,
        drw,
        drw_lim_min,
        drw_lim_max,
        confidence_level,
        poly_fit_params,
        plot_fit=True,
        plot_in_log_scale=True):
    """
    Makes the plot (in current axis figure) of the data points and fitted curve for random walk dimension (power law).

    Parameters
    ----------
    x_all : array of floats
        x-coordinates of all data points

    y_all : array of floats
        y-coordinates of all data points

    x : array of floats
        x-coordinates of data points used for fitting (a subset of `x_all`)
    
    y : array of floats
        y-coordinates of data points used for fitting (a subset of `y_all`)

    drw : float
        random walk dimension
    
    drw_lim_min : float
        lower limit for random walk dimension, provided from the 
        uncertainty on the slope of the fitted line (where a confidence 
        interval at a confidence level `confidence_level` derived from 
        Gaussian distribution is used)

    drw_lim_max : float
        upper limit for random walk dimension, provided from the 
        uncertainty on the slope of the fitted line (where a confidence 
        interval at a confidence level `confidence_level` derived from 
        Gaussian distribution is used)

    confidence_level : float
        confidence level, float in the interval (0, 1), used to compute the 
        uncertainty for the line fitting (and for the fractal dimension)

    poly_fit_params : array of shape (2, ) or None
        array of parameters of the fitted polynom (line); in particular:
        `df = -poly_fit_params[0]`; if no fit was done, `poly_fit_params` is `None`

    plot_fit : bool ; default : True
        indicates if the plot of the fitted curve is done (in the current figure axis);
        if `False`, only the data points are plotted

    plot_in_log_scale : bool, default: True
        indicates if the plot is in log-log scale (along x- and y-axes)

    Returns
    -------
    None
    """
    # Estimation with the fitted line
    if plot_fit:
        xx = np.linspace(x.min(), x.max(), 200)
        yy = np.power(10, poly_fit_params[0] * np.log10(xx) + poly_fit_params[1])

        xx_all = np.linspace(x_all.min(), x_all.max(), 200)
        yy_all = np.power(10, poly_fit_params[0] * np.log10(xx_all) + poly_fit_params[1])

    # Plot parameters
    xlabel = r'$t$ : time step'
    ylabel = r'$R^2$ : mean square distance'

    title = r'$R^2\propto t^{2/d_{rw}}$' + r', $d_{rw}$' + f'={drw:.5f} in [{drw_lim_min:.5f}, {drw_lim_max:.5f}] [{100*confidence_level:.2g}% - inter.]' 

    color_data_all      = 'tab:blue'
    marker_data_all     = '.'
    markersize_data_all = 5

    color_data_used      = 'tab:orange'
    marker_data_used     = '.'
    markersize_data_used = 5

    color_fit_data_used = 'red'
    ls_fit_data_used    = 'solid'
    lw_fit_data_used    = 1.

    color_fit_data_all = 'red'
    ls_fit_data_all    = 'dotted'
    lw_fit_data_all    = 1.

    # Figure
    # ------
    # plt.figure(figsize=(10, 6))
    plt.plot(x_all, y_all, ls='', marker=marker_data_all , markersize=markersize_data_all , color=color_data_all , label='data')
    if len(x):
        plt.plot(x    , y    , ls='', marker=marker_data_used, markersize=markersize_data_used, color=color_data_used, label='data used for fitting')
    if plot_fit:
        plt.plot(xx_all, yy_all, ls=ls_fit_data_all , lw=lw_fit_data_all , color=color_fit_data_all)
        plt.plot(xx    , yy    , ls=ls_fit_data_used, lw=lw_fit_data_used, color=color_fit_data_used, label='fit')
    
    if plot_in_log_scale:
        plt.xscale('log')
        plt.yscale('log')
    
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.title(title)
    plt.grid()
    plt.legend()
    # plt.show()

    return
# ----------------------------------------------------------------------------
