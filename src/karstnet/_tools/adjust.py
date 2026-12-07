"""
Module `_tools.adjust`
------------------------

The module `_tools.adjust` is accessible as `tools`. It contains functions
to perform adjustment of a graph.
"""

import numpy as np
import networkx as nx

import karstnet as kn


# =============================================================================
# Function for adjusting graph
# =============================================================================

# ----------------------------------------------------------------------------
def remove_simple_cycles(
        G, 
        max_cycle_len=None,
        n_iter_max = None,
        node_weight=None,
        edge_weight=None,
        node_attr_mode='mean',
        node_attr_list=None,
        return_node_merging_count_dict=False,
        return_node_merging_list_dict=False,
        verbose=0):
    """
    Simplifies a graph by removing simple cycles.

    The function `networkx.simple_cyles` is used to identify the cycles.
    The nodes of any cycle whose length (in number of nodes) not exceeding 
    `max_cylcle_len` (if specified) are removed and replaced by one node, 
    and the edges issued from the removed nodes are removed and replaced 
    by new edges issued from the new node.

    The procedure is iterative: at each iteration, only cycles that
    don't share common nodes are treated.

    At each iteration, a new node has the label of the first node in the 
    cycle it comes from. In particular, the set of output nodes (labels) 
    is a subset of the set of input nodes (labels).

    The node attributes in the output graph are computed according to the 
    attributes of the nodes merged (aggregated) from the input graph, using 
    the mode(s) specified in `node_attr_mode`

    - `node_attr_mode='first'`: the attribute of the "first" node in the cycle is used
    - `node_attr_mode='mean'`: mean is used
    - `node_attr_mode='medoid'`: medoid is used, the medoid of the subgraph of the \
    input graph induced by the nodes aggregated in one cluster is computed, where \
    the medoid is the node realizing the minimum of the sum of the shortest path lengths \
    wrt. `edgg_weight` to any other node

    The edge attributes are not considered for new edges.

    The function returns an output graph (simplified as described above),
    and, optionally, the dictionary of merged nodes from the input graph,
    and / or the dictionary of the number of merged nodes from the input 
    graph.

    Note: this function should not be used if too many cycles are present
    (function `nx.simple_cycles` can be very time consuming in this case).

    Parameters
    ----------
    G : networkx.Graph
        input graph

    max_cycle_len : int, optional
        maximum cycle length (in number of nodes): cycles with more nodes
        are kept;
        by default (`None`): cycle length not limited
    
    n_iter_max : int, optional
        maximal number of iteration(s)
        by default (`None`): as many iterations as needed to remove all 
        cycles (not exceeding a length of `max_cycle_len`)
    
    edge_weight : str, optional
        name of the edge attribute used as weight (for computing distance
        between nodes);
        by default (`None`) : all edges have a weight of 1

    node_weight : str, optional
        name of the node attribute used as weight to compute the weighted
        mean if `node_attr_mode` is set to 'mean'

    node_attr_mode : str {'first', 'mean'} (or list of strs), default: 'mean'
        string or list of strings, the strings indicate how the node attributes
        (for nodes that are part of a cycle) are computed at each iteration
        in the output graph (see above)

        - if string: the same operation (mode) is used for all considered \
        node attributes
        - if list of strings: the length of the list must be equal to the \
        the list `node_attr_list`, and `node_attr_mode[i]` indicates the \
        operation (mode) used for the node attribute `node_attr_list[i]`

        Note that if the operation is not possible for an attribute, it will be ignored.
        
    node_attr_list : list of strs, optional
        list of node attributes of the input graph to be included in 
        the output graph;
        by default (`None`): the list of all nodes attributes is considered

    return_node_merging_count_dict : bool, default: False
        if `True`, the dictionary `node_merging_count_dict` is returned
        (see below)

    return_node_merging_list_dict : bool, default: False
        if `True`, the dictionary `node_merging_list_dict` is returned
        (see below)

    verbose : int, default: 0
        verbose mode, larger value implies more info printed

    Returns
    -------
    G_out : networkx.Graph
        output graph (simplifed as described above)

    node_merging_count_dict : dict
        return if `return_node_merging_count_dict=True`; dictionary with

        - key: node label in the input graph
        - value:
            - 0 if the node has been removed in the output graph
            - k > 0 if the node is in the output graph, k being the number of \
            nodes in the input graph that have been merged to form this node \
            in the output graph

    node_merging_list_dict : dict, optional
        return if `return_node_merging_list_dict=True`; dictionary with

        - key: node label in the input graph
        - value: the list of nodes in the input graph that have been merged to \
        form this node in the output graph
    """

    # Check node attributes of the input graph to be considered in the output graph
    # and corresponding operation (mode)

    # Get keys (attribute names) in the input graph
    # # - all keys
    # keys = [list(G.nodes[i].keys()) for i in G.nodes()] # list of lists
    # node_attr_all = np.unique([xij for xi in keys for xij in xi])
    # # - from one node
    # node_attr_all = G.nodes[list(G.nodes())[0]].keys()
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

        if np.any([s not in ('first', 'mean', 'medoid') for s in node_attr_mode]):
            raise ValueError('Entry of the list `node_attr_mode` is not valid')

    else: # `node_attr_mode` assumed to be a string
        if node_attr_mode not in ('first', 'mean', 'medoid'):
            raise ValueError('`node_attr_mode` is not valid')
        node_attr_mode = len(node_attr_list)*[node_attr_mode]

    # Initialize `node_merging_list_dict` (may be used even if not returned)
    node_merging_list_dict = {u:[u] for u in G.nodes()}
    
    # Copy graph to initialize output graph (G_out)
    G_out = G.copy()
    
    if n_iter_max is None:
        n_iter_max = G_out.number_of_nodes()

    for n_iter in range(n_iter_max):
        # Get simple cycles to be removed
        cycle_nodes_list = [c for c in nx.simple_cycles(G_out, length_bound=max_cycle_len)]

        # Remove cycles so that two cycles do not have common nodes
        i0 = 0
        while i0 < len(cycle_nodes_list) - 1:
            ind = np.ones(len(cycle_nodes_list), dtype='bool')
            for i in range(i0+1, len(cycle_nodes_list)):
                for x in cycle_nodes_list[i]:
                    if x in cycle_nodes_list[i0]:
                        ind[i] = False
                        break
            cycle_nodes_list = [cycle_nodes_list[i] for i in np.where(ind)[0]]
            i0 = i0+1
            
        # Number of new nodes
        n_new_nodes = len(cycle_nodes_list)

        if verbose > 0:
            print(f'Iteration {n_iter+1} : number of cycles to simplify = {n_new_nodes}')

        if n_new_nodes == 0:
            break # exit for loop

        # Update `node_merging_list_dict`
        for c in cycle_nodes_list:
            for u in c[1:]:
                node_merging_list_dict[c[0]].extend(node_merging_list_dict[u])
                node_merging_list_dict[u] = []

        # Set list of nodes to remove (all except first node in each cycle)
        nodes_list_to_remove = [u for c in cycle_nodes_list for u in c[1:]]

        # Set new edges according to the edges involving nodes that will be removed
        # - Set dictionary with
        #   - key: current node label
        #   - value: list of indices of the cycles containing the node
        node2cycle = {u:[] for u in G_out.nodes()}
        for i, c in enumerate(cycle_nodes_list):
            for u in c:
                node2cycle[u].append(i)
        # -> node u s.t. node2cycle[u] is a non empty list will be removed

        new_edges = []
        for i, c in enumerate(cycle_nodes_list):
            for u in c[1:]:
                edges = []
                for v in G_out.neighbors(u):
                    if len(node2cycle[v]) == 0:
                        edges.append((c[0], v))
                    else:
                        for j in node2cycle[v]:
                            if j != i:
                                edges.append((c[0], cycle_nodes_list[j][0]))
                for e in edges:
                    if [e[0], e[1]] not in new_edges and [e[1], e[0]] not in new_edges:
                        new_edges.append(e)

        # Remove nodes in cycle
        G_out.remove_nodes_from(nodes_list_to_remove)

        # Add new edges
        G_out.add_edges_from(new_edges)

        # --- End for loop iter ---

    # Compute medoid of each cluster (box) and set cluster (box) diameter, if needed
    if 'medoid' in node_attr_mode:
        medoid_id_dict = {} # initialization of the dictionary
        
        for u, u_list in node_merging_list_dict.items():
            if len(u_list) == 0:
                continue
            
            if len(u_list) == 1:
                medoid_id_dict[u] = u_list[0]
            else:            
                G_cluster = nx.subgraph(G, u_list)
                
                d_sum_min = np.inf
                for (v, dist_from_v) in nx.all_pairs_dijkstra_path_length(G_cluster, weight=edge_weight):
                    d_sum = np.asarray(list(dist_from_v.values())).sum()
                    if d_sum < d_sum_min:
                        medoid = v
                        d_sum_min = d_sum

                medoid_id_dict[u] = medoid

    # Set node attributes (according to `node_attr_list` and `node_attr_mode`)
    failed_attr_list = [] # attributes in node_attr_list that could not be set in the output graph
    for attr, mode in zip(node_attr_list, node_attr_mode):
        d = nx.get_node_attributes(G, attr, default=np.nan) # dictionary node_label:value_of_attribute in input graph
        if mode == 'first':
            for u, u_list in node_merging_list_dict.items():
                if len(u_list) <= 1:
                    continue
                G_out.nodes[u][attr] = d[u_list[0]][attr]

        elif mode == 'mean':
            try:
                v0 = list(d.values())[0] # value of one node in G
                if node_weight is None:
                    for u, u_list in node_merging_list_dict.items():
                        if len(u_list) <= 1:
                            continue
                        G_out.nodes[u][attr] = np.nanmean(np.asarray([np.atleast_1d(d[v]) for v in u_list]), axis=0)
                else:
                    for u, u_list in node_merging_list_dict.items():
                        if len(u_list) <= 1:
                            continue
                        values = np.asarray([np.atleast_1d(d[v]) for v in u_list])
                        w = np.asarray([G.nodes[v][node_weight] for v in u_list]).reshape(-1, 1)
                        ind = np.all(~np.isnan(values), axis=1)
                        G_out.nodes[u][attr] = np.sum(values[ind]*w[ind], axis=0)/np.sum(w[ind])

                if isinstance(v0, list):
                    for u in G_out.nodes():
                        G_out.nodes[u][attr] = list(G_out.nodes[u][attr])

                elif isinstance(v0, np.ndarray):
                    for u in G_out.nodes():
                        G_out.nodes[u][attr] = np.asarray(G_out.nodes[u][attr])

                elif isinstance(v0, tuple):
                    for u in G_out.nodes():
                        G_out.nodes[u][attr] = tuple(float(x) for x in G_out.nodes[u][attr])

                else:
                    for u in G_out.nodes():
                        G_out.nodes[u][attr] = float(G_out.nodes[u][attr][0])

            except:
                print(f'Warning: attribute {attr} could not be set in the output graph')
                failed_attr_list.append(attr)
                pass

        elif mode == 'medoid':
            for u in G_out.nodes():
                G_out.nodes[u][attr] = d[medoid_id_dict[u]]

    # Remove node attributes that are not in `node_attr_list` or that failed to be set in the output graph
    remove_node_attr_list = failed_attr_list
    # for attr in kn.utils.get_node_attribute_names(G_out):
    #     if attr not in node_attr_list:
    #         remove_node_attr_list.append(attr)
    for attr in set([k for n in G_out.nodes for k in G_out.nodes[n].keys()]):
        if attr not in node_attr_list:
            remove_node_attr_list.append(attr)
    
    for attr in remove_node_attr_list:
        # kn.utils.remove_node_attribute(G_out, attr)
        for u in G_out.nodes():
            if attr in G_out.nodes[u].keys():
                del G_out.nodes[u][attr]

    out = [G_out]
    if return_node_merging_count_dict:
        node_merging_count_dict = {u:len(u_list) for u, u_list in node_merging_list_dict.items()}
        out.append(node_merging_count_dict)

    if return_node_merging_list_dict:
        out.append(node_merging_list_dict)

    if len(out) == 1:
        out = out[0]
    else:
        out = tuple(out)
    
    return out
# ----------------------------------------------------------------------------
