"""
Module `_tools.spectral_embedding`
----------------------------------

The module `_tools.spectral_embedding` is accessible as `tools`. It contains functions
to perform spectral embedding of a graph.
"""

import numpy as np
import networkx as nx

import karstnet as kn


# =============================================================================
# Function for K-means
# =============================================================================

# -----------------------------------------------------------------------------
def kmeans(
        points, 
        nclusters, 
        fixed_cluster_list=None, 
        coord_weight=None, 
        max_iter=100, 
        tol=1e-4, 
        seed=None, 
        verbose=0):
    """
    Performs K-means clustering on a set of points.

    Parameters
    ----------
    points : 2d numpy array of shape (n, d)
        points in dimension d:

        - points[i] : coordinates of i-th points 
    
    nclusters : int (> 0)
        number of clusters

    fixed_cluster_list: list of lists of ints, optional
        if given:
        
        - fixed_cluster_list[i]: list of the indices of points that \
        form one cluster

        by default (`None`): no fixed cluster set as constraint

    coord_weight : 1d numpy array of shape (d, ), optional
        weights for each coordinate dimension to compute the distance between points; 
        by default (`None`): all dimensions are equally weighted;

    max_iter : int, default: 100
        maximum number of iterations to perform
    
    tol : float (> 0), default: 1e-4
        tolerance for convergence, i.e. the algorithm stops if the
        norm of the difference between new and old centers is less than `tol`
    
    seed : int, optional
        random seed for reproducibility; the first set of cluster centers is 
        selected randomly among the input points;
        by default (`None`): no seed is set
    
    verbose : int, default: 0
        verbosity level: higher value means more verbose output

    Returns
    -------
    centers : 2d numpy array of shape (nclusters, d)
        coordinates of the cluster centers, in dimension d:
        
        - centers[i] : coordinates of the i-th cluster center

    cluster_ind : 1d numpy array of shape (n,)
        index of the cluster to which each point belongs, with:

        - cluster_ind[i] : index of the cluster to which the i-th point belongs        
    """
    if not isinstance(points, np.ndarray) or points.ndim != 2:
        raise ValueError("`kmeans`: points must be a 2D array (numpy.ndarray)")

    if nclusters <= 0:
        raise ValueError("`kmeans`: number of clusters must be positive")

    if nclusters > points.shape[0]:
        raise ValueError("`kmeans`: number of clusters must be less than or equal to number of points")
    
    if fixed_cluster_list is not None:
        if not isinstance(fixed_cluster_list, list) and not isinstance(fixed_cluster_list, tuple):
            raise ValueError("`kmeans`: `fixed_cluster_list` should be a list (or tuple) of lists of ints")
        
        nfixed_clusters = len(fixed_cluster_list)
        if nfixed_clusters > nclusters:
            raise ValueError("`kmeans`: number of fixed clusters (length of `fixed_cluster_list`) is greater than `nclusters`")

        all_nodes = list(range(points.shape[0]))
        for node_list in fixed_cluster_list:
            if not isinstance(node_list, list) and not isinstance(node_list, tuple) and not (isinstance(node_list, np.ndarray) and node_list.ndim == 1):
                raise ValueError("`kmeans`: any element of `fixed_cluster_list` should be a sequence of ints")
        
            if len(np.intersect1d(node_list, all_nodes)) != len(node_list):                
                raise ValueError("`kmeans`: an element of `fixed_cluster_list` is invalid")
            
        all_fixed_nodes = [i for node_list in fixed_cluster_list for i in node_list]
        if len(np.unique(all_fixed_nodes)) != len(all_fixed_nodes):
            raise ValueError("`kmeans`: fixed clusters (elements of `fixed_cluster_list`) are not disjoint")
    else:
        nfixed_clusters = 0

    if coord_weight is not None:
        if len(coord_weight) != points.shape[1]:
            raise ValueError("`kmeans`: `coord_weight` must have the same length as the number of dimensions of points")
        
        if np.any(coord_weight <= 0):
            raise ValueError("`kmeans`: `coord_weight` must be positive for all dimensions")
        
        points = points * coord_weight  # Apply coordinate weights to points

    # else:
    #     # If coord_weight is not provided, set it to 1 for each dimension
    #     coord_weight = np.ones(points.shape[1])

    if nfixed_clusters > 0:
        # Compute centers (and cluster indices) for fixed clusters
        fixed_centers = np.vstack([points[node_list].mean(axis=0) for node_list in fixed_cluster_list])
        fixed_cluster_ind = np.zeros(points.shape[0], dtype='int')

        for i, node_list in enumerate(fixed_cluster_list):
            fixed_cluster_ind[node_list] = i

        # Get list of "free" points and number of "free" clusters
        free_nodes = np.setdiff1d(all_nodes, all_fixed_nodes)
        points = np.vstack([points[i] for i in free_nodes])

        nclusters = nclusters - nfixed_clusters
        if nclusters > points.shape[0]:
            raise ValueError("`kmeans`: number of free clusters must be less than or equal to number of free points")
        
        if nclusters == 0:
            if points.shape[0] > 0:
                raise ValueError("`kmeans`: no free cluster, but it remains free points")

            return fixed_centers, fixed_cluster_ind

    if seed is not None:
        np.random.seed(seed)

    # Initialize centers randomly from the points
    ind = np.random.choice(points.shape[0], nclusters, replace=False)
    centers = points[ind]

    # Initialize convergence flag
    converge = False

    for iter in range(max_iter):
        # Assign each point to the nearest center
        cluster_ind = np.asarray([np.argmin(np.sum((point - centers)**2, axis=1)) for point in points])
        # cluster_ind = np.asarray([np.argmin(np.linalg.norm(point - centers, axis=1)) for point in points])
        # cluster_ind = np.asarray([np.argmin(np.linalg.norm(coord_weight * (point - centers), axis=1)) for point in points])

        # Recalculate centers as the mean of each cluster
        new_centers = np.asarray([points[cluster_ind == i].mean(axis=0) for i in range(nclusters)])

        # Check for convergence
        if np.all(np.linalg.norm(new_centers - centers, axis=1) < tol):
            converge = True

        centers = new_centers

        if converge:
            break

    if not converge:
        raise ValueError(f'K-means did not converge after {max_iter} iterations (tol={tol})')

    if verbose > 0:
        print(f'K-means converged after {iter+1} iterations (tol={tol})')

    if nfixed_clusters > 0:
        # Integrate fixed centers and update cluster indices
        # - centers
        centers = np.vstack((fixed_centers, centers))
        # - update cluster indices
        cluster_ind = cluster_ind + nfixed_clusters        
        for i, j in enumerate(free_nodes):
            fixed_cluster_ind[j] = cluster_ind[i]
        cluster_ind = fixed_cluster_ind

    if coord_weight is not None:
        # If `coord_weight` was applied, apply its inverse for the centers
        centers = centers / coord_weight

    return centers, cluster_ind
# -----------------------------------------------------------------------------

# =============================================================================
# Spectral embedding - reducing graph based on K-means
# =============================================================================

# ----------------------------------------------------------------------------
def reduce_graph_spectral_kmeans(
        G, 
        nclusters,
        embedding_space_dim,
        edge_weight=None,
        node_attr_mode='mean', 
        node_attr_list=None,
        fixed_cluster_dict=None,
        eigval=None, 
        eigvec=None, 
        return_new_id_dict=False,
        return_orig_id_dict=False,
        return_medoid_id_dict=False,
        return_cluster_diameter_dict=False,
        seed=None,
        kmeans_kwargs=None,
        verbose=0):
    """
    Reducing (coarsening) graph via spectral embedding and K-means.

    The input graph `G` is assumed to be connected (one connected component); 
    it is reduced (coarsened) by applying the following procedure.
    
    1. Spectral embedding.
    The `n` graph nodes are embedded in a space of dimension `m=embedding_space_dim`
    as follows. Let :math:`u_j` and :math:`\\lambda_j`, :math:`j=0, \\ldots, n-1`, be
    the eigenvectors and eigenvalues of the Laplacian matrix of `G`, with 
    :math:`0 = \\lambda_0 < \\lambda_1 \\leq \\ldots \\lambda_{n-1}`. The graph node of index
    `i` (:math:`i = 0, \\ldots, n-1`) is represented by the point of coordinate 
    :math:`(u_1(i), \\ldots, u_m(i))`; i.e. with `U` the :math:`n\times m` matrix
    whose columns are the first eigenvectors with strictly positive eigenvalues
    of the Laplacian matrix, the rows of `U` are the points representing the
    graph nodes

    2. K-means (with coordinate weight) in the embedding space.
    Then the K-means algorithm is applied on the points representing the graph nodes
    in the embedding space, with the coordinate `j` re-scaled (weighted) by 
    :math:`\\lambda_j^{-1/2}`, i.e. the points
    :math:`(\\lambda_1^{-1/2}\\cdot u_1(i), \\ldots, \\lambda_m^{-1/2}\\cdot u_m(i))`
    are considered

    3. Building the reduced (coarse) graph.
    The clusters resulting from K-means are retrieved and form the new 
    nodes (super-nodes) in the output graph. The node attributes (properties) in 
    the output graph (if any) are defined according to the keyword argument 
    `node_attr_mode` from the attributes of the original graph nodes in the cluster 
    
    - `node_attr_mode='mean'`: mean is used
    - `node_attr_mode='medoid'`: medoid is used, in that case each cluster must be \
    connected, i.e. must have one connected component; the medoid of the subgraph of the \
    input graph induced by the nodes in the cluster is computed, where the medoid is the \
    node realizing the minimum of the sum of the shortest path lengths wrt. inverse of \
    `edge_weight` (i.e., wrt. resistances (instead of conductances determining the Laplacian \
    matrix)) to any other node
    
    Finally, an edge is set between two super-nodes if the two corresponding clusters are 
    linked in the original graph.

    An explicit list of node attributes can be specified by the parameters
    `node_attr_list`, and the corresponding operation for the aggregation 
    (in cluster) can be specified in a list by the parameters `node_attr_mode`. 
    By default, all node attributes are considered, and the same operation is 
    applied.

    Moreover, a pre-defined clusters may be set with the parameter 
    `fixed_cluster_dict`: dictionary with input graph node labels as keys and
    integer as values, where the nodes with the same value > 0 form a cluster
    (super-node in the output graph ; the nodes with value <= 0 (or not in the
    dictionary) are treated with the K-means algorithm (no constraint on those
    nodes).
    
    Parameters
    ----------
    G : networkx.Graph
        input graph
    
    ncluster : int (> 0)
        number of clusters, i.e. number of (super-)nodes in output graph,
        including pre-defined fixed cluster (if any, given via `fixed_cluster_dict`)
    
    embedding_space_dim : int (> 0)
        space dimension for spectral embedding (dimension of the space on which
        K-means is applied)

    edge_weight : str, optional
        name of the edge attribute used as weight (for the Laplacian matrix);
        by default (`None`) : all edges have a weight of 1

    node_attr_mode : str {'mean', 'medoid'} (or list of strs), default: 'mean'
        string or list of strings, the strings indicate how the node attributes 
        are computed in the reduced graph (see above)

        - if string: the same operation (mode) is used for all considered \
        node attributes
        - if list of strings: the length of the list must be equal to the length \
        of the list `node_attr_list`, and `node_attr_mode[i]` indicates the \
        operation (mode) used for the node attribute `node_attr_list[i]`

        Note that if the operation is not possible for an attribute, it will be ignored.
        
    node_attr_list : list of strs, optional
        list of node attributes of the input graph to be included in 
        the reduced graph;
        by default (`None`): the list of all nodes attributes is considered
    
    fixed_cluster_dict : dict, optional
        dictionary defining pre-defined clusters, the keys are input graph node 
        labels, and the values integer ids; the id 0 is the default id attached to 
        any node that is not listed in the keys; the nodes with the same id > 0 form
        a pre-defined cluster;
        by default (`None`): not applied, i.e. no extra constraint on clusters
      
    eigval : 1d-array, optional
        array of shape (m, ), with `embedding_space_dim+1` <= m <= n, where
        n is the number of input graph nodes, the m first eigen values of the 
        Laplacian matrix, in ascending order, i.e. for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`;
        by default (`None`): the first m = `embedding_space_dim+1` eigen values 
        are computed

    eigvec : 2d-array, optional
        array of shape (n, m), where `embedding_space_dim`+1 <= m <= n, with n
        the number of input graph nodes, the m first eigen vectors in columns 
        (orthogonal and of norm 1) corresponding to the eigen values `eigval`; 
        for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`;
        by default (`None`): the first m = `embedding_space_dim+1` eigen vectors 
        are computed

    return_new_id_dict : bool, default: False
        if `True`, the dictionary `new_id_dict` is returned, where
        the keys are the node ids (labels) in the input graph, and the values
        are the corresponding node ids in the output graph (cluster ids)
        
    return_orig_id_dict : bool, default: False
        if `True`, the dictionary `orig_id_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the lists of the corresponding node ids (labels) in the input graph
        (original ids)
        
    return_medoid_id_dict : bool, default: False
        if `True`, the dictionary `medoid_id_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the node ids (labels) in the input graph of the cluster medoids;
        the medoid of the subgraph of the input graph induced by the nodes in a
        considered cluster is computed, where the medoid is the node realizing the
        minimum of the sum of the shortest path lengths (wrt. inverse of edge weight,
        i.e. wrt. resistances (instead of conductances determining the Laplacian matrix))
        to any other node

    return_cluster_diameter_dict : bool, default: False
        if `True`, the dictionary `cluster_diameter_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the diameter of the cluster (box), i.e. the maximal
        distance (in the original graph, wrt. inverse of edge weight) between two nodes 
        in the cluster
        
    seed : int, optional
        seed number for initializing the random number generator

    kmeans_kwargs : dict, optional
        keyword arguments passed to the function `kmeans`, the keys
        `fixed_cluster_list`, `coord_weight`, `verbose` must not be given 
        (set in the current function)

    verbose : int, default: 0
        verbose mode, larger value implies more info printed

    Returns
    -------
    G_red : networkx.Graph
        reduced graph (see above)
    
    new_id_dict : dict, optional
        returned if `return_new_id_dict=True`: dictionary giving the new id
        (label of node in the output graph) (value) for each original id (label of 
        node in the input graph) (key) (see `return_new_id_dict` above);
        note: this property can be attached to nodes of the input graph `G` with:
        `nx.set_node_attributes(G, new_id_dict, 'new_id')`

    orig_id_dict : dict, optional
        returned if `return_orig_id_dict=True`: dictionary giving the list of 
        original ids (labels of nodes in the input graph) (value) for each new id 
        (label of node in the output graph) (key) (see `return_orig_id_dict` above);
        note: this property can be attached to nodes of the output graph `G_red` with:
        `nx.set_node_attributes(G_red, orig_id_dict, 'orig_id')`

    medoid_id_dict : dict, optional
        returned if `return_medoid_id_dict=True`: dictionary giving the medoid
        id of the cluster (box) (label of node in the input graph) (value), for each 
        new id (label of node in the output graph) (key) (see `return_medoid_id_dict` 
        above);
        note: this property can be attached to nodes of the output graph `G_red` with:
        `nx.set_node_attributes(G_red, medoid_id_dict, 'medoid_id')`

    cluster_diameter_dict : dict, optional
        returned if `return_cluster_diameter_dict=True`: dictionary giving the diameter 
        of the cluster (box) (value), for each new id (label of node in the output graph) 
        (key) (see `return_cluster_diameter_dict` above);
        note: this property can be attached to nodes of the output graph `G_red` with:
        `nx.set_node_attributes(G_red, cluster_diameter_dict, 'cluster_diameter')`
    """
    if verbose > 0:
        print(f'Reduce (coarsen) graph via spectral embedding and K-means...')

    # Check if input graph is connected
    if nx.number_connected_components(G) > 1:
        raise ValueError('Input graph is not connected (more than one connected component)')
    
    # Check embedding space dimension
    if not isinstance(embedding_space_dim, int) or embedding_space_dim < 1 or embedding_space_dim > G.number_of_nodes()-1:
        raise ValueError('`embedding_space_dim` is not valid (must be an integer in [1, number of graph nodes - 1])')

    # Check node attributes of the input graph to be considered in the reduced graph
    # and corresponding operation (mode)

    # Get keys (attribute names) in the input graph
    # # - all keys
    # keys = [list(G_copy.nodes[i].keys()) for i in G_copy.nodes()] # list of lists
    # node_attr_all = np.unique([xij for xi in keys for xij in xi])
    # # - from one node
    # node_attr_all = G_copy.nodes[list(G_copy.nodes())[0]].keys()
    node_attr_all = kn.utils.get_node_attribute_names(G)

    # Check given node attributes name
    if node_attr_list is not None:
        if not np.all([k in node_attr_all for k in node_attr_list]):
            raise ValueError('Attribute name does not exist, check `attr_node_list` parameters')
    else:
        node_attr_list = node_attr_all

    # Check given mode
    if isinstance(node_attr_mode, list):
        if len(node_attr_mode) != len(node_attr_list):
            raise ValueError('Length of the list `node_attr_mode` is not valid')

        if np.any([s not in ('mean', 'medoid') for s in node_attr_mode]):
            raise ValueError('Entry of the list `node_attr_mode` is not valid')

    else: # `node_attr_mode` assumed to be a string
        if node_attr_mode not in ('mean', 'medoid'):
            raise ValueError('`node_attr_mode` is not valid')
        node_attr_mode = len(node_attr_list)*[node_attr_mode]

    # Set correspondance between node label and node index
    node_label2index = {u:i for i, u in enumerate(G.nodes())}
    node_index2label = {i:u for i, u in enumerate(G.nodes())}

    if seed is not None:
        np.random.seed(seed)

    # Set list of fixed cluster for K-means
    fixed_cluster_list = None # Initialization
    if fixed_cluster_dict is not None:
        ids = np.unique(list(fixed_cluster_dict.values())) # all ids
        ids = np.asarray([id for id in ids if id != 0])    # remove id 0
        nfixed_clusters = len(ids)
        if nfixed_clusters:
            fixed_cluster_list = [[] for _ in range(nfixed_clusters)]
            for u, id in fixed_cluster_dict.items():
                if id != 0:
                    j = np.where(ids == id)[0][0]
                    fixed_cluster_list[j].append(node_label2index[u])

    # Compute (if needed) the eigenvalue and eigenvectors of the Laplacian matrix
    if verbose > 0:
        print(f'Get or compute eigenvalues and eigenvectors of the Laplacian matrix...')
    
    if eigvec is None or eigval is None:
        eigval, eigvec = kn.tools.laplacian_eigs(G, edge_weight=edge_weight, k=embedding_space_dim+1)
    elif eigvec.shape[1] < embedding_space_dim+1 or len(eigval) < embedding_space_dim+1:
        raise ValueError('dimension of `eigvec` and/or `eigval` is not valid')

    # Do K-means:
    #   Let u[j] and lambda[j] the eigenvectors and eigenvalues of the Laplacian matrix,
    #   with lambda[0] = 0 < lambda[1] <= ... 
    #   K-means is applied on the points representing the graph nodes:
    #   - point i : node i of the graph with coordinates [u[1][i], ..., u[embedding_space_dim][i]]
    #   - coordinate j of all points are rescaled by lambda[j]^{-1/2}
    if verbose > 0:
        print(f'Apply K-means in the spectral embedding space (dim={embedding_space_dim}, nclusters={nclusters})...')

    if kmeans_kwargs is not None:
        if 'fixed_cluster_list' in kmeans_kwargs.keys():
            raise ValueError(f"'fixed_cluster_list' must not be given in `kmeans_kwargs`") 
        if 'coord_weight' in kmeans_kwargs.keys():
            raise ValueError(f"'coord_weight' must not be given in `kmeans_kwargs`") 
        if 'verbose' in kmeans_kwargs.keys():
            raise ValueError(f"'verbose' must not be given in `kmeans_kwargs`") 
    else:
        kmeans_kwargs = {}
    
    points = eigvec[:, 1:embedding_space_dim+1]
    coord_weight = 1./np.sqrt(eigval[1:embedding_space_dim+1])
    try:
        _, cluster_ind = kmeans(
                            points,
                            nclusters,
                            fixed_cluster_list=fixed_cluster_list,
                            coord_weight=coord_weight,
                            **kmeans_kwargs)
    except Exception as exc:
        raise ValueError(f'exc')

    # Set dictionary `nodes_orig_id_dict` according to cluster index
    nodes_new_id_dict = {node_index2label[i]:int(cluster_ind[i]) for i in range(G.number_of_nodes())}

    # Set the list of original ids for each new id (in a dictionary)
    # (returned optionally, and used for computing mean or medoid of node attributes over cluster (see below))
    nodes_orig_id_dict = {i:[] for i in range(nclusters)}
    for id in G.nodes():
        nodes_orig_id_dict[nodes_new_id_dict[id]].append(id)

    # Check if every cluster is connected, and split them if needed
    cluster_ncc = np.asarray([nx.number_connected_components(nx.subgraph(G, nodes_orig_id_dict[i])) for i in range(nclusters)])
    # print('nodes_new_id_dict =', nodes_new_id_dict)
    # print('nodes_orig_id_dict =', nodes_orig_id_dict)
    # print('cluster_ncc =', cluster_ncc)
    if np.any(cluster_ncc !=1 ):
        k = nclusters
        ind = np.where(cluster_ncc > 1)[0]
        for i in ind:
            if verbose > 1:
                print(f'Warning: ... cluster {i} has {cluster_ncc[i]} connected components, split this cluster into {cluster_ncc[i]} clusters')
            cc_nodes_list = [cc for cc in nx.connected_components(nx.subgraph(G, nodes_orig_id_dict[i]))]
            nodes_orig_id_dict[i] = list(cc_nodes_list[0])
            for cc_nodes in cc_nodes_list[1:]:
                for u in cc_nodes:
                    nodes_new_id_dict[u] = nclusters
                nodes_orig_id_dict[nclusters] = list(cc_nodes)
                nclusters += 1
        
        if verbose > 0:
            print(f'Warning: some clusters had more than one connected component, and have been split ({nclusters} clusters at total)')

    # Build the reduced (coarse) graph (output)
    if verbose > 0:
        print(f'Build the output graph (reduced / coarse graph) ...')
    
    G_red = nx.Graph()
    # Set nodes (clusters in the reduced graph)
    G_red.add_nodes_from(range(nclusters))
    # Set edges (links between clusters in the reduced graph)
    for u, v in G.edges():
        if nodes_new_id_dict[u] != nodes_new_id_dict[v]:
            G_red.add_edge(nodes_new_id_dict[u], nodes_new_id_dict[v])

    # Compute medoid of each cluster (box) and set cluster (box) diameter, if needed
    compute_medoid_dict = return_medoid_id_dict or 'medoid' in node_attr_mode
    if compute_medoid_dict or return_cluster_diameter_dict:
        if compute_medoid_dict:
            medoid_id_dict = {} # initialization of the dictionary
        
        if return_cluster_diameter_dict:
            cluster_diameter_dict = {} # initialization of the dictionary

        for i in G_red.nodes():
            G_cluster = nx.subgraph(G, nodes_orig_id_dict[i])
            # if nx.number_connected_components(G_cluster) > 1: # already checked above
            #     raise ValueError('A cluster is not connected (after K-means)')

            if edge_weight is not None:
                w = nx.get_node_attributes(G_cluster, edge_weight) # get "conductance" in Laplacian matrix 
                w = {u:1/v for u, v in w.items()}                  # set "resistance" (1/conductance) to compute distance
                nx.set_node_attributes(G_cluster, w, 'w')
                dist_edge_weight = 'w'
            else:
                dist_edge_weight = None
        
            if compute_medoid_dict:
                d_sum_min = np.inf
                for (u, dist_from_u) in nx.all_pairs_dijkstra_path_length(G_cluster, weight=dist_edge_weight):
                    d_sum = np.asarray(list(dist_from_u.values())).sum()
                    if d_sum < d_sum_min:
                        medoid = u
                        d_sum_min = d_sum

                medoid_id_dict[i] = medoid

            if return_cluster_diameter_dict:
                cluster_diameter_dict[i] = nx.diameter(G_cluster, weight=dist_edge_weight)

    # Set node attributes in the reduced graph (according to `node_attr_list` and `node_attr_mode`)
    failed_attr_list = [] # attributes in node_attr_list that could not be set in the output graph
    for attr, mode in zip(node_attr_list, node_attr_mode):
        d = nx.get_node_attributes(G, attr, default=np.nan) # dictionary original_id:value_of_attribute

        if mode == 'mean':
            try:
                v0 = list(d.values())[0] # value of one node in G
                for i in G_red.nodes():
                    # G_red.nodes[i][attr] = attr_type(np.nanmean(np.asarray([np.atleast_1d(d[j]) for j in nodes_orig_id_dict[i]]), axis=0))
                    G_red.nodes[i][attr] = np.nanmean(np.asarray([np.atleast_1d(d[j]) for j in nodes_orig_id_dict[i]]), axis=0)

                if isinstance(v0, list):
                    for i in G_red.nodes():
                        G_red.nodes[i][attr] = list(G_red.nodes[i][attr])

                elif isinstance(v0, np.ndarray):
                    for i in G_red.nodes():
                        G_red.nodes[i][attr] = np.asarray(G_red.nodes[i][attr])

                elif isinstance(v0, tuple):
                    for i in G_red.nodes():
                        G_red.nodes[i][attr] = tuple(float(x) for x in G_red.nodes[i][attr])
                
                else:
                    for i in G_red.nodes():
                        G_red.nodes[i][attr] = float(G_red.nodes[i][attr][0])

            except:
                print(f'Warning: attribute {attr} could not be set in the output graph')
                failed_attr_list.append(attr)
                pass
        
        elif mode == 'medoid':
            for i in G_red.nodes():
                G_red.nodes[i][attr] = d[medoid_id_dict[i]]

    # Remove node attributes that are not in `node_attr_list` or that failed to be set in the output graph
    remove_node_attr_list = failed_attr_list
    # for attr in kn.utils.get_node_attribute_names(G_red):
    #     if attr not in node_attr_list:
    #         remove_node_attr_list.append(attr)
    for attr in set([k for n in G_red.nodes for k in G_red.nodes[n].keys()]):
        if attr not in node_attr_list:
            remove_node_attr_list.append(attr)
    
    for attr in remove_node_attr_list:
        # kn.utils.remove_node_attribute(G_red, attr)
        for u in G_red.nodes():
            if attr in G_red.nodes[u].keys():
                del G_red.nodes[u][attr]

    out = [G_red]
    if return_new_id_dict:
        out.append(nodes_new_id_dict)
    if return_orig_id_dict:
        out.append(nodes_orig_id_dict)
    if return_medoid_id_dict:
        out.append(medoid_id_dict)
    if return_cluster_diameter_dict:
        out.append(cluster_diameter_dict)
   
    if len(out) == 1:
        out = out[0]
    else:
        out = tuple(out)

    return out
# ----------------------------------------------------------------------------
