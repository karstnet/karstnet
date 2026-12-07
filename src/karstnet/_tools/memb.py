"""
Module `_tools.memb`
--------------------

The module `_tools.memb` is accessible as `tools`. It contains functions
related to maximum excluded mass burning algorithm.
"""


import numpy as np
import networkx as nx
import scipy
import matplotlib.pyplot as plt
import time

import karstnet as kn


# =============================================================================
# Maximum Excluded Mass Burning (MEMB) algorithm
# =============================================================================

# ----------------------------------------------------------------------------
def reduce_graph_memb(
        G, 
        r=1, 
        edge_weight=None,
        node_attr_mode='mean', 
        node_attr_list=None,
        node_group_id_dict=None,
        return_new_id_dict=False,
        return_orig_id_dict=False,
        return_center_id_dict=False,
        return_medoid_id_dict=False,
        return_cluster_diameter_dict=False,
        seed=None,
        verbose=0):
    """
    Maximum Excluded Mass Burning (MEMB) - for weighted and unweigted graphs.

    The Maximum-Excluded Mass Burning (MEMB) algorithm, based 
    on a radius `r`, consists of a box covering of the input graph nodes
    where each cluster (box) has a diameter of at most `2*r` and each cluster
    is connected, i.e. for any pair of nodes in the cluster, there exists a path 
    entirely in the cluster between the two nodes.

    A reduced graph is provided by the box covering, where
    - the (new) nodes are the clusters (boxes) (also called super-nodes)
    - two (super-)nodes C1, C2, are linked by an edge if there exists two \
    nodes u1, u2 of the input graph in the clusters corresponding to C1, C2 \
    that are linked with an edge

    The idea of the MEMB algorithm is to used clusters centered on nodes 
    of the input graph: for a node c in the graph, the center of a cluster, 
    all nodes u at a distance from c less than or equal to `r` are can be 
    considered in the cluster of center c.
    
    The algorithm proceeds in 3 steps.

    1. Identifying the centers in the original graph.    
    
    (i) All nodes are marked as uncovered and non-centers.
    
    (ii) For all non-center nodes x (including already covered nodes),
    the excluded mass is computed, i.e. the number of uncovered nodes
    in the cluster centered at x, and among these nodes, select a 
    node c realizing the maximum of the excluded mass, and mark c 
    as a center.

    (iii) Mark all the nodes in the cluster centered at c (i.e. nodes 
    at a distance from c less than or equal to r) as covered

    (iv) Repeat steps (ii) and (iii) until all nodes are covered.

    2. Creating the clusters.

    (i) Assign an id to each center.

    (ii) For all nodes, compute the central distance, i.e. the distance
    to the nearest center.

    (iii) Set a list of all non-center nodes, sorted according to 
    increasing central distance.

    (iv) Take the first node u of the list, select one of its 
    neighbors, v, with a smaller central distance, and assign the id
    of v to u. Remove the node u from the list.

    (v) Repeat (iv) until the list is empty.

    3. Building the reduced graph.

    Finally, the nodes having the same id form one cluster (connected
    in the original graph by construction). The reduced graph is 
    then computed such that:
    
    - one node is one cluster, with node attributes (if any) defined \
    according to the keyword argument `node_attr_mode` from the attributes \
    of the original graph nodes in the cluster (`node_attr_mode='center'`: \
    atttribute from the central node is used, `node_attr_mode='mean'`: mean \
    is used, `node_attr_mode='medoid'`: medoid is used, the medoid of the subgraph \
    of the input graph induced by the nodes in the cluster is computed, where the \
    medoid is the node realizing the minimum of the sum of the shortest path lengths \
    (wrt. `edge_weight`) to any other node
    - an edge is set between two nodes if the two corresponding clusters \
    are linked in the original graph

    An explicit list of node attributes can be specified by the parameters
    `node_attr_list`, and the corresponding operation for the aggregation 
    (in cluster) can be specified in a list by the parameters `node_attr_mode`. 
    By default, all node attributes are considered, and the same operation is 
    applied.

    Moreover, a "group id" can be assigned to the nodes of the original graph
    with the parameter `node_group_id_dict`, with the following meaning: two 
    nodes with a different group id must be in a different cluster (box). By
    default, the group id 0 is used (for node without group id). The algorithm
    starts by "deconnecting" the different groups, which ensures that two 
    nodes with different group ids will never be in a same cluster.
    
    Parameters
    ----------
    G : networkx.Graph
        input graph
    
    r : int or float, default: 1
        radius of a cluster (distance to a central node; every node connected 
        to a central node with at most `r` may belong to the same cluster)
    
    edge_weight : str, optional
        name of the edge attribute used as weight (for computing distance
        between nodes);
        by default (`None`) : all edges have a weight of 1

    node_attr_mode : str {'mean', 'center', 'medoid'} (or list of strs), default: 'mean'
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
    
    node_group_id_dict : dict, optional
        dictionary of "group id", the keys are the input graph node labels, and
        the values an integer group id; the id 0 is the default id attached to 
        any node that is not listed in the keys; nodes with different group
        ids will be grouped in different clusters;
        by default (`None`): not applied, i.e. no extra constraint on clusters
   
    return_new_id_dict : bool, default: False
        if `True`, the dictionary `new_id_dict` is returned, where
        the keys are the node ids (labels) in the input graph, and the values
        are the corresponding node ids in the output graph (cluster ids)
        
    return_orig_id_dict : bool, default: False
        if `True`, the dictionary `orig_id_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the lists of the corresponding node ids (labels) in the input graph
        (original ids)
        
    return_center_id_dict : bool, default: False
        if `True`, the dictionary `center_id_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the node ids (labels) in the input graph of the cluster centers
        (according to the MEMB algorithm)

    return_medoid_id_dict : bool, default: False
        if `True`, the dictionary `medoid_id_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the node ids (labels) in the input graph of the cluster medoids;
        the medoid of the subgraph of the input graph induced by the nodes in a
        considered cluster is computed, where the medoid is the node realizing the
        minimum of the sum of the shortest path lengths (wrt. edge weight) to any 
        other node

    return_cluster_diameter_dict : bool, default: False
        if `True`, the dictionary `cluster_diameter_dict` is returned, where
        the keys are the node ids (labels) in the output graph (cluster), and the 
        values are the diameter of the cluster (box), i.e. the maximal
        distance (in the original graph, wrt. edge weight) between two nodes in 
        the cluster
    
    seed : int, optional
        seed number for initializing the random number generator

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

    center_id_dict : dict, optional
        returned if `return_center_id_dict=True`: dictionary giving the MEMB center id
        of the cluster (box) (label of node in the input graph) (value) for each new id 
        (label of node in the output graph) (key) (see `return_center_id_dict` above);
        note: this property can be attached to nodes of the output graph `G_red` with:
        `nx.set_node_attributes(G_red, center_id_dict, 'center_id')`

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

    References
    ----------
    - C. Song, L. K. Gallos, S. Havlin, and H. A. Makse (2007), \
    How to calculate the fractal dimension of a complex network: \
    the box covering algorithm, doi: 10.1088/1742-5468/2007/03/P03006}
    """
    if node_group_id_dict is not None:
        for x in G.nodes():
            if x not in node_group_id_dict.keys():
                node_group_id_dict[x] = 0

        edges_rm_list = [e for e in G.edges() if node_group_id_dict[e[0]] != node_group_id_dict[e[1]]]
        G_copy = G.copy()
        G_copy.remove_edges_from(edges_rm_list)
        # gc.remove_edges_from(edges_list)
        # gc = nx.connected_components(gc)
        # return gc
    else:
        G_copy = G
        edges_rm_list = []

    if seed is not None:
        np.random.seed(seed)

    # Check node attributes of the input graph to be considered in the reduced graph
    # and corresponding operation (mode)

    # Get keys (attribute names) in the input graph
    # # - all keys
    # keys = [list(G_copy.nodes[i].keys()) for i in G_copy.nodes()] # list of lists
    # node_attr_all = np.unique([xij for xi in keys for xij in xi])
    # # - from one node
    # node_attr_all = G_copy.nodes[list(G_copy.nodes())[0]].keys()
    node_attr_all = kn.utils.get_node_attribute_names(G_copy)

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

        if np.any([s not in ('center', 'mean', 'medoid') for s in node_attr_mode]):
            raise ValueError('Entry of the list `node_attr_mode` is not valid')

    else: # `node_attr_mode` assumed to be a string
        if node_attr_mode not in ('center', 'mean', 'medoid'):
            raise ValueError('`node_attr_mode` is not valid')
        node_attr_mode = len(node_attr_list)*[node_attr_mode]


    # Step 1: Identifying the centers in the original graph
    # ------

    # (i) All nodes are marked as uncovered and non-centers.
    nodes_uncovered_dict = {id:True for id in G_copy.nodes()}
    nodes_center_dict = {id:False for id in G_copy.nodes()}

    if edge_weight is None:
        if verbose > 0:
            print(f'MEMB (unweighted graph) - Computing shortest path length for any pair of nodes (with cutoff {r})...')
        cost_from = dict(nx.all_pairs_shortest_path_length(G_copy, cutoff=r))
    else:
        if verbose > 0:
            print(f'MEMB (weighted graph) - Computing shortest path length for any pair of nodes (with cutoff {r})...')
        cost_from = dict(nx.all_pairs_dijkstra_path_length(G_copy, cutoff=r, weight=edge_weight))

    n_nodes_uncovered = G_copy.number_of_nodes() # or any positive integer
    
    if verbose > 0:
        print('MEMB - Selecting node centers...')
    
    # Loop until all nodes are covered
    n_centers = 0
    while n_nodes_uncovered:
        if verbose > 1:
            print(f'... Number of centers: {n_centers:5d}, Number of uncovered nodes:  {n_nodes_uncovered:5d}')

        # (ii) For all non-center nodes x (including already covered nodes),
        # the excluded mass is computed, i.e. the number of uncovered nodes
        # in the cluster centered at x
        nodes_em_dict = {id:0 for id in G_copy.nodes()}

        for id in G_copy.nodes():
            if nodes_center_dict[id]:
                continue

            nodes_em_dict[id] = len([j for j in cost_from[id].keys() if nodes_uncovered_dict[j]])

        # print('...', 'nodes_em_dict', nodes_em_dict)

        # Select a node c realizing the maximum of the excluded mass, and mark c as a center
        em_max = np.asarray(list(nodes_em_dict.values())).max()
        nodes_em_max_list = [k for k, v in nodes_em_dict.items() if v == em_max]
        if len(nodes_em_max_list) > 1:
            id = nodes_em_max_list[np.random.randint(len(nodes_em_max_list))]
        else: # len(nodes_em_max_list) == 1
            id = nodes_em_max_list[0]
        nodes_center_dict[id] = True
        n_centers = n_centers + 1

        # print('...', 'new center', id)
        
        # (iii) Mark all the nodes in the cluster centered at c (i.e. nodes 
        # at a distance from c less than or equal to r) as covered
        for j in cost_from[id].keys():
            nodes_uncovered_dict[j] = False

        # Update the number of uncovered nodes
        n_nodes_uncovered = np.asarray(list(nodes_uncovered_dict.values())).sum()

    if verbose > 0:
        print(f'MEMB - Number of centers: {n_centers:d}')

    # print('n_nodes_uncovered', n_nodes_uncovered)
    # print('nodes_uncovered_dict', nodes_uncovered_dict)
    # print('nodes_center_dict', nodes_center_dict)

    # Step 2. Creating the clusters.
    # -------
        
    if verbose > 0:
        print('MEMB - Assigning new id to node centers...')
    
    # (i) Assign an id to each center.
    nodes_center_list = [k for k, v in nodes_center_dict.items() if v]
    nodes_new_id_dict = {i:-1 for i in G_copy.nodes()}
    for i, k in enumerate(nodes_center_list):
        nodes_new_id_dict[k] = i

    if verbose > 0:
        print('MEMB - Computing distance to node centers for all nodes...')

    # (ii) For all nodes, compute the central distance, i.e. the distance
    # to the nearest center.    
    nodes_central_dist_dict = {id:np.asarray([v for j, v in cost_from[id].items() if nodes_center_dict[j]]).min() for id in G_copy.nodes()}

    # (iii) Sort the nodes according to increasing central distance
    nodes_central_dist_dict = {k:v for k, v in sorted(nodes_central_dist_dict.items(), key=lambda item: item[1])}

    if verbose > 0:
        print('MEMB - Assigning new id for non-center nodes...')

    # (iv) For each non-center node u (visiting in order such that the central 
    # distance is increasing), select one of its neighbors, v, with a smaller 
    # central distance, and assign the id of v to u.
    if edge_weight is None:
        for id, d in nodes_central_dist_dict.items():
            if nodes_center_dict[id]:
                continue
            
            id_smaller_dist_list = [j for j in G_copy.neighbors(id) if nodes_central_dist_dict[j] < d]

            if len(id_smaller_dist_list) > 1:
                id_smaller_dist = id_smaller_dist_list[np.random.randint(len(id_smaller_dist_list))]
            else: # len(id_smaller_dist_list) == 1
                id_smaller_dist = id_smaller_dist_list[0]
            nodes_new_id_dict[id] = nodes_new_id_dict[id_smaller_dist]
    
    else:
        for id, d in nodes_central_dist_dict.items():
            if nodes_center_dict[id]:
                continue
        
            id_smaller_dist_list = [j for j in G_copy.neighbors(id) if nodes_central_dist_dict[j] < d and nodes_central_dist_dict[j] + G_copy.edges[id, j][edge_weight] <= r]

            if len(id_smaller_dist_list) > 1:
                id_smaller_dist = id_smaller_dist_list[np.random.randint(len(id_smaller_dist_list))]
            else: # len(id_smaller_dist_list) == 1
                id_smaller_dist = id_smaller_dist_list[0]
            nodes_new_id_dict[id] = nodes_new_id_dict[id_smaller_dist]
    
    # Set the list of original ids for each new id (in a dictionary)
    # (returned optionally, and used for computing mean or medoid of node attributes over cluster (see below))
    nodes_orig_id_dict = {i:[] for i in range(n_centers)}
    for id in G_copy.nodes():
        nodes_orig_id_dict[nodes_new_id_dict[id]].append(id)

    if verbose > 0:
        print('MEMB - Building the reduced graph...')

    # Step 3. Building the reduced graph.
    # -------
    # WORK ON G FROM HERE (NOT G_copy)!
    G_red = nx.Graph()
    # Set nodes (clusters in the reduced graph)
    G_red.add_nodes_from(range(n_centers))
    # Set edges (links between clusters in the reduced graph)
    for u, v in G.edges():
        if nodes_new_id_dict[u] != nodes_new_id_dict[v]:
            G_red.add_edge(nodes_new_id_dict[u], nodes_new_id_dict[v])

    # # Set cluster (box) diameter if needed
    # if return_cluster_diameter_dict:
    #     cluster_diameter_dict = {i: nx.diameter(nx.subgraph(G, nodes_orig_id_dict[i]), weight=edge_weight) for i in G_red.nodes()}

    # # Set node attributes in the reduced graph (according to `node_attr_list` and `node_attr_mode`)
    # for attr, mode in zip(node_attr_list, node_attr_mode):
    #     d = nx.get_node_attributes(G, attr, default=np.nan) # dictionary original_id:value_of_attribute
    #     if mode == 'center':
    #         for c in nodes_center_list:
    #             G_red.nodes[nodes_new_id_dict[c]][attr] = d[c]
    #     elif mode == 'mean':
    #         v0 = list(d.values())[0] # value of one node in G
    #         if hasattr(v0, '__len__'):
    #             # attr_type = type(v0)[0]     # attribute type
    #             for i in G_red.nodes():
    #                 # G_red.nodes[i][attr] = attr_type(np.nanmean(np.asarray([np.atleast_1d(d[j]) for j in nodes_orig_id_dict[i]]), axis=0))
    #                 G_red.nodes[i][attr] = np.nanmean(np.asarray([np.atleast_1d(d[j]) for j in nodes_orig_id_dict[i]]), axis=0)
    #         else:
    #             for i in G_red.nodes():
    #                 G_red.nodes[i][attr] = np.nanmean(np.asarray([np.atleast_1d(d[j]) for j in nodes_orig_id_dict[i]]), axis=0)[0]

    # Compute medoid of each cluster (box) and set cluster (box) diameter, if needed
    compute_medoid_dict = return_medoid_id_dict or 'medoid' in node_attr_mode
    if compute_medoid_dict or return_cluster_diameter_dict:
        if compute_medoid_dict:
            medoid_id_dict = {} # initialization of the dictionary
        
        if return_cluster_diameter_dict:
            cluster_diameter_dict = {} # initialization of the dictionary

        for i in G_red.nodes():
            G_cluster = nx.subgraph(G, nodes_orig_id_dict[i])
        
            if compute_medoid_dict:
                d_sum_min = np.inf
                for (u, dist_from_u) in nx.all_pairs_dijkstra_path_length(G_cluster, weight=edge_weight):
                    d_sum = np.asarray(list(dist_from_u.values())).sum()
                    if d_sum < d_sum_min:
                        medoid = u
                        d_sum_min = d_sum

                medoid_id_dict[i] = medoid

            if return_cluster_diameter_dict:
                cluster_diameter_dict[i] = nx.diameter(G_cluster, weight=edge_weight)

    # Set node attributes in the reduced graph (according to `node_attr_list` and `node_attr_mode`)
    failed_attr_list = [] # attributes in node_attr_list that could not be set in the output graph
    for attr, mode in zip(node_attr_list, node_attr_mode):
        d = nx.get_node_attributes(G, attr, default=np.nan) # dictionary original_id:value_of_attribute
        if mode == 'center':
            for c in nodes_center_list:
                G_red.nodes[nodes_new_id_dict[c]][attr] = d[c]

        elif mode == 'mean':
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
    if return_center_id_dict:
        center_id_dict = {i:u for u, i in nodes_new_id_dict.items() if nodes_center_dict[u]}
        out.append(center_id_dict)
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

# ----------------------------------------------------------------------------
def graph_fractal_dimension_with_memb(
        G,
        r_values=np.arange(1, 101),
        min_n_edges_fraction=0.02,
        min_n_edges_lim=3,
        data_points_removed_first_fraction=0.33,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        pos_attr='pos',
        memb_edge_weight=None,
        memb_node_attr_mode='mean',
        memb_node_attr_list=None,
        memb_node_group_id_dict=None,
        return_poly_fit_params=True,
        return_poly_fit_params_cov=True,
        return_index_used_for_fit=True,
        return_G_red_mean_edge_length_list=True,
        return_G_red_n_nodes_list=True,
        return_G_red_n_edges_list=True,
        return_G_red_r_list=False,
        return_G_red_list=False,
        seed=None,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True):
    """
    Computes the fractal dimension of a graph by using MEMB algorithm.

    This function computes a sequence of reduced graphs by applying MEMB to 
    the given graph (with increasing radius) (function `reduce_graph_memb`); 
    then, assuming the relationship
    
    .. math::
        N \\propto \\lambda^{-d_f}

    where :math:`N` is number of graph nodes and :math:`\\lambda` the mean edge 
    length in reduced graph, the fractal dimension :math:`d_f` is obtained by 
    fitting a line on the log-log plot of :math:`N` as function of :math:`\\lambda`.

    Parameters
    ----------
    G : networkx.Graph
        input graph
    
    r_values : sequence of ints or floats
        sequence of radius values for reducing input graph, the sequence should
        be in ascending order);
        see function `reduce_graph_memb`
        
    min_n_edges_fraction : float, default: 0.02
        see `min_n_edges_lim`

    min_n_edges_lim : int, default: 3
        with `m = max(min_n_edges_lim, int(min_n_edges_fraction * G_n_edges))`, where 
        `G_n_edges` is the number of edges in the input graph:
        as soon as the reduced graph has a number of edges smaller than `m`, this 
        graph is not retained and the sequence of reduced graph is stopped (hence, it 
        is important that the sequence `r_values` is in ascending order)

    data_points_removed_first_fraction : float, default : 0.33
        see `data_points_removed_last_fraction`

    data_points_removed_last_fraction : float, default : 0.0
        `data_points_removed_first_fraction` and `data_points_removed_last_fraction` are
        positive numbers in (0, 1); sequences of mean edge lengths and number of nodes,
        including input graph and successive reduced graphs constitute the data
        points; 
        the fraction `data_points_removed_first_fraction`, resp.
        `data_points_removed_last_fraction`, at the beginning, resp. end, of the
        data points are removed before doing the fit (line on the log-log plot);
        this allows to deal with the "extreme" data points (the sequence  `r_values` 
        should be in ascending order)

    confidence_level : float, default: 0.95
        confidence level, float in the interval (0, 1), to compute the 
        uncertainty for the line fitting (and for the fractal dimension)

    pos_attr : str, default: 'pos'
        name of the node attribute for position

    memb_edge_weight : str, optional
        name of the edge attribute used as weight for the MEMB algorithm;
        parameter `edge_weight` passed to the function `reduce_graph_memb`

    memb_node_attr_mode : str {'mean', 'center'} (or list of strs), default: 'mean'
        string or list of strings, the strings indicate how the node attributes 
        are computed for the MEMB algorithm;
        parameter `node_attr_mode` passed to the function `reduce_graph_memb`

    memb_node_attr_list : list of strs, optional
        list of node attributes of the input graph to be included in 
        the reduced graphs for the MEMB algorithm;
        parameter `node_attr_list` passed to the function `reduce_graph_memb`;
        by default (`None`): `memb_node_attr_list` is set [`pos_attr`]

    memb_node_group_id_dict : dict, optional
        dictionary of "group id", the keys are the input graph node labels, and
        the values an integer id; the id 0 is the default id attached to 
        any node that is not listed in the keys; nodes with different group
        ids will be in grouped in different clusters;
        parameter `node_group_id_dict` passed to the function `reduce_graph_memb`;

    return_poly_fit_params : bool, default: True
        if `True`, the array (shape (2, )) of parameters of the fitted 
        polynom (line) is returned

    return_poly_fit_params_cov : bool, default: True
        if `True`, the array (shape (2, 2)) of parameters covariance of the 
        fitted polynom (line) is returned
    
    return_index_used_for_fit: bool, default: True
        if `True`, the starting (included) and ending (excluded) indices of the sequence 
        of data points (from original graph followed by successive reduced graph) used 
        for fitting is returned
    
    return_G_red_mean_edge_length_list : bool, default: True
        if `True`, the list of mean edge length of all computed reduced graphs 
        is returned; note: the mean edge length of the original graph (`G`) is 
        also returned

    return_G_red_n_nodes_list : bool, default: True
        if `True`, the list of number of nodes of all computed reduced graphs
        is returned; note: the number of nodes of the original graph (`G`) is 
        also returned

    return_G_red_n_edges_list : bool, default: True
        if `True`, the list of number of edges of all computed reduced graphs
        is returned; note: the number of edges of the original graph (`G`) is 
        also returned

    return_G_red_r_list : bool, default: False
        if `True`, the list of radius values for computing reduced graphs 
        is returned

    return_G_red_list : bool, default: False
        if `True`, the list of all computed reduced graphs is returned
    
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
        
        - df : float
            fractal dimension
    
        - df_delta : float
            uncertainty for fractal dimension, the interval `df +/- df_delta` 
            corresponds to the confidence interval at a confidence level 
            `confidence_level` derived from Gaussian distribution
    
        - confidence_level : float
            confidence level used to compute the uncertainty for the line fitting 
            
        - poly_fit_params : array of shape (2, ), optional
            returned if `return_poly_fit_params=True`:
            array of parameters of the fitted polynom (line); in particular:
            `df = -poly_fit_params[0]`

        - poly_fit_params_cov : array of shape (2, 2), optional
            returned if `return_poly_fit_params_cov=True`:
            array (shape (2, 2)) of parameters covariance of the fitted polynom 
            (line); in particular: 
            `df_delta = scipy.stats.norm.ppf((1+confidence_level)/2) * np.sqrt(poly_fit_params_cov[0, 0])`
        
        - index_used_for_fit : list of two ints, optional
            returned if `return_index_used_for_fit=True`:
            starting (included) index and ending (excluded) index of the sequence of
            data points (from original graph followed by successive reduced graph) used for fitting
        
        - G_mean_edge_length : float, optional
            returned if `return_G_red_mean_edge_length_list=True`: 
            mean edge length of the input graph

        - G_n_nodes : float, optional
            returned if `return_G_red_n_nodes_list=True`: 
            number of nodes of the input graph

        - G_n_edges : float, optional
            returned if `return_G_red_n_edges_list=True`: 
            number of nodes of the input graph

        - G_red_mean_edge_length_list : list of floats, optional
            returned if `return_G_red_mean_edge_length_list=True`: 
            the list of mean edge length of graphs used to compute the 
            fractal dimension (by line fitting on the log-log plot (see above)) is 
            returned; note that if `account_for_original_graph=True`: the entry at
            index 0 corresponds to the input graph, and the next entries to the 
            reduced graphs

        - G_red_n_nodes_list : list of ints, optional
            returned if `return_G_red_n_nodes_list=True`: 
            the list of number of nodes of reduced graphs

        - G_red_n_edges_list : list of ints, optional
            returned if `return_G_red_n_edges_list=True`:
            the list of number of edges of reduced graphs

        - G_red_r_list : bool, list of ints or floats, optional
            returned if `return_G_red_r_list=True`:
            the list of radius values for computing reduced graphs

        - G_red_list : list of networkx.Graph, optional
            returned if `return_G_red_list=True`: 
            the list of reduced graphs
    """
    if seed is not None:
        np.random.seed(seed)

    if memb_node_attr_list is None:
        memb_node_attr_list = [pos_attr]

    G_n_nodes = G.number_of_nodes()
    G_n_edges = G.number_of_edges()
    min_n_edges = max(min_n_edges_lim, int(min_n_edges_fraction * G.number_of_edges()))
    
    if verbose > 0:
        print(f'Compute Reduced graphs (MEMB); original graph: #nodes = {G_n_nodes}, #edges = {G_n_edges}; min #edges for red. graph: {min_n_edges}')

    G_mean_edge_length = kn.utils.mean_edge_length(G, pos_attr=pos_attr)
    # G_mean_edge_length = \
    #     np.mean(np.sqrt(
    #         np.sum(np.asarray(
    #             [np.asarray(G.nodes[u][pos_attr]) - np.asarray(G.nodes[v][pos_attr]) for u, v in G.edges()]
    #         )**2, axis=1)
    #     ))

    G_red_mean_edge_length_list = []
    G_red_n_nodes_list = []

    if return_G_red_n_edges_list:
        G_red_n_edges_list = []

    if return_G_red_r_list:
        G_red_r_list = []
    
    if return_G_red_list:
        G_red_list = []
        
    t1_all = time.time()
    for r in r_values:
        t1 = time.time()
        G_red = reduce_graph_memb(
            G, 
            r=r, 
            edge_weight=memb_edge_weight,
            node_attr_mode=memb_node_attr_mode,
            node_attr_list=memb_node_attr_list,
            node_group_id_dict=memb_node_group_id_dict,
            return_new_id_dict=False, 
            return_orig_id_dict=False,
            return_center_id_dict=False, 
            return_medoid_id_dict=False,
            return_cluster_diameter_dict=False,
            seed=None,
            verbose=verbose-1)
        t2 = time.time()

        G_red_n_nodes = G_red.number_of_nodes()
        G_red_n_edges = G_red.number_of_edges()
        if verbose > 0:
            print(f'MEMB, r = {r:.3g}: #nodes = {G_red_n_nodes}, #edges = {G_red_n_edges}, elapsed time : {t2-t1:.2f} sec')

        if G_red_n_edges < min_n_edges:
            if verbose > 0:
                print(f'Stop MEMB (#edges = {G_red_n_edges} < {min_n_edges})')
            break

        G_red_mean_edge_length_list.append(kn.utils.mean_edge_length(G_red, pos_attr=pos_attr))
        # G_red_mean_edge_length_list.append(
        #     np.mean(np.sqrt(
        #         np.sum(np.asarray(
        #             [np.asarray(G_red.nodes[u][pos_attr]) - np.asarray(G_red.nodes[v][pos_attr]) for u, v in G_red.edges()]
        #         )**2, axis=1)
        #     ))
        # )
        
        G_red_n_nodes_list.append(G_red_n_nodes)
        
        if return_G_red_n_edges_list:
            G_red_n_edges_list.append(G_red_n_edges)
    
        if return_G_red_r_list:
            G_red_r_list.append(r)

        if return_G_red_list:
            G_red_list.append(G_red)
        
    t2_all = time.time()
    if verbose > 0:
        print(f'Total elapsed time (MEMBs): {t2_all-t1_all:.2f} sec')

    if verbose > 0:
        print(f'Compute fractal dimension (line fitting on log-log plot of number of nodes as function of mean edge length)')

    # Compute fractal dimension (line fitting on log-log plot of number of nodes as function of mean edge length)
    # -----------------------------------------------------------------------------------------------------------
    # Data (all)
    x0 = G_mean_edge_length
    y0 = G_n_nodes
    x_all = np.asarray([x0] + G_red_mean_edge_length_list)
    y_all = np.asarray([y0] + G_red_n_nodes_list)

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get fractal dimension df, and df_delta
    if poly_fit_params is not None:
        df = - poly_fit_params[0] # - slope
        fit_ok = True
    else:
        df = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        df_delta = t * np.sqrt(poly_fit_params_cov[0, 0]) # slope_delta
    else:
        df_delta = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_fractal_dimension(
            x_all, y_all, x, y, x0, y0, df, df_delta, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale)

    # Set output dictionary
    out_dict = {'df': df, 'df_delta': df_delta, 'confidence_level': confidence_level}

    if return_poly_fit_params:
        out_dict['poly_fit_params'] = poly_fit_params

    if return_poly_fit_params_cov:
        out_dict['poly_fit_params_cov'] = poly_fit_params_cov

    if return_index_used_for_fit:
        out_dict['index_used_for_fit'] = [n1, n2]

    if return_G_red_mean_edge_length_list:
        out_dict['G_red_mean_edge_length_list'] = G_red_mean_edge_length_list
        out_dict['G_mean_edge_length'] = G_mean_edge_length

    if return_G_red_n_nodes_list:
        out_dict['G_red_n_nodes_list'] = G_red_n_nodes_list
        out_dict['G_n_nodes'] = G_n_nodes

    if return_G_red_n_edges_list:
        out_dict['G_red_n_edges_list'] = G_red_n_edges_list
        out_dict['G_n_edges'] = G_n_edges

    if return_G_red_r_list:
        out_dict['G_red_r_list'] = G_red_r_list
    
    if return_G_red_list:
        out_dict['G_red_list'] = G_red_list

    return out_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_fractal_dimension_with_memb_update(
        out_dict,
        data_points_removed_first_fraction=0.33,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True):
    """
    Updates the fit (power law) for the fractal dimension.

    It is assumed that the function `graph_fractal_dimension_with_memb` has 
    already been run, and that the output dictionary `out_dict` contains the keys 
    `G_red_mean_edge_length_list`, `G_red_n_nodes_list`, `G_mean_edge_length`, 
    `G_n_nodes`; 
    the fit is updated by changing the fractions of data points removed at the 
    beginning and end of the sequences of data points.

    See function `graph_fractal_dimension_with_memb` for details.

    Note: this function operates inplace on the `out_dict` dictionary (it is
    updated and returned).

    Parameters
    ----------
    out_dict : dict
        output dictionary of the function `graph_fractal_dimension_with_memb`;
        the dictionary should contain the keys `G_red_mean_edge_length_list`, 
        `G_red_n_nodes_list`, `G_mean_edge_length`, `G_n_nodes`
    
    data_points_removed_first_fraction : float, default : 0.33
        see `data_points_removed_last_fraction`

    data_points_removed_last_fraction : float, default : 0.0
        `data_points_removed_first_fraction` and `data_points_removed_last_fraction` are
        positive numbers in (0, 1); sequences of mean edge lengths and number of nodes,
        including input graph and successive reduced graphs constitute the data
        points; 
        the fraction `data_points_removed_first_fraction`, resp.
        `data_points_removed_last_fraction`, at the beginning, resp. end, of the
        data points are removed before doing the fit (line on the log-log plot);
        this allows to deal with the "extreme" data points (the sequence  `r_values` 
        should be in ascending order)

    confidence_level : float, default: 0.95
        confidence level, float in the interval (0, 1), to compute the 
        uncertainty for the line fitting (and for the fractal dimension)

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
    if 'G_red_mean_edge_length_list' not in out_dict.keys() or \
       'G_red_n_nodes_list' not in out_dict.keys() or \
       'G_mean_edge_length' not in out_dict.keys() or \
       'G_n_nodes' not in out_dict.keys():
        raise ValueError('The input dictionary `out_dict` should contain the keys `G_red_mean_edge_length_list`, `G_red_n_nodes_list`, `G_mean_edge_length`, `G_n_nodes`')

    if verbose > 0:
        print(f'Compute fractal dimension (line fitting on log-log plot of number of nodes as function of mean edge length)')

    # Compute fractal dimension (line fitting on log-log plot of number of nodes as function of mean edge length)
    # -----------------------------------------------------------------------------------------------------------
    # Data (all)
    x0 = out_dict['G_mean_edge_length']
    y0 = out_dict['G_n_nodes']
    x_all = np.asarray([x0] + out_dict['G_red_mean_edge_length_list'])
    y_all = np.asarray([y0] + out_dict['G_red_n_nodes_list'])

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get fractal dimension df, and df_delta
    if poly_fit_params is not None:
        df = - poly_fit_params[0] # - slope
        fit_ok = True
    else:
        df = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        df_delta = t * np.sqrt(poly_fit_params_cov[0, 0]) # slope_delta
    else:
        df_delta = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_fractal_dimension(
            x_all, y_all, x, y, x0, y0, df, df_delta, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale)

    # Update output dictionary
    out_dict['df'] = df
    out_dict['df_delta'] = df_delta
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
def plot_fit_fractal_dimension(
        x_all,
        y_all,
        x,
        y,
        x0,
        y0,
        df,
        df_delta,
        confidence_level,
        poly_fit_params,
        plot_fit=True,
        plot_in_log_scale=True):
    """
    Makes the plot (in current axis figure) of the data points and fitted curve for fractal dimension (power law).

    Parameters
    ----------
    x_all : array of floats
        x-coordinates of all data points (including original graph)

    y_all : array of floats
        y-coordinates of all data points (including original graph)

    x : array of floats
        x-coordinates of data points used for fitting (a subset of `x_all`)
    
    y : array of floats
        y-coordinates of data points used for fitting (a subset of `y_all`)

    x0 : float
        x-coordinate for the original graph
    
    y0 : float
        y-coordinate for the original graph

    df : float
        fractal dimension
    
    df_delta : float
        uncertainty for fractal dimension, the interval `df +/- df_delta` 
        corresponds to the confidence interval at a confidence level 
        `confidence_level` derived from Gaussian distribution
    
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
    df_lim_min = df - df_delta
    df_lim_max = df + df_delta
    
    # Estimation with the fitted line
    if plot_fit:
        xx = np.linspace(x.min(), x.max(), 200)
        yy = np.power(10, poly_fit_params[0] * np.log10(xx) + poly_fit_params[1])

        xx_all = np.linspace(x_all.min(), x_all.max(), 200)
        yy_all = np.power(10, poly_fit_params[0] * np.log10(xx_all) + poly_fit_params[1])

    # Plot parameters
    xlabel = r'$\lambda$ : mean edge length'
    ylabel = r'$N$ : number of nodes'

    title = r'$N\propto \lambda^{-df}$' + f', df={df:.5f} in [{df_lim_min:.5f}, {df_lim_max:.5f}] [{100*confidence_level:.2g}% - inter.]'

    color_orig      = 'blue'
    marker_orig     = 'D'
    markersize_orig = 5

    color_data_all      = 'tab:blue'
    marker_data_all     = 'o'
    markersize_data_all = 5

    color_data_used      = 'tab:orange'
    marker_data_used     = 'o'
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
    plt.plot(x0, y0, ls='', marker=marker_orig, markersize=markersize_orig, color=color_orig, label='original graph')
    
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
