"""
Module `_tools.flow`
--------------------

The module `_tools.flow` is accessible as `tools`. It contains functions
related to laplacian matrices and flow (in laminar regime) in a graph.
"""

import numpy as np
import networkx as nx
import scipy
import matplotlib.pyplot as plt
import time

import karstnet as kn


# ============================================================================
# Tools for (laminar) flow in graph
# ============================================================================

# ----------------------------------------------------------------------------
def solve_flow_without_bc(
        G,
        q_nodes_dict,
        edge_weight=None,
        k=None, 
        eigval=None, 
        eigvec=None, 
        **kwargs):
    """
    Solves the flow problem in a connected graph.

    Computes the potential at each node in the graph, given the source term 
    (entering fluxes) at the graph nodes.

    The source term (entering fluxes) at the graph nodes is given by `q_nodes_dict`.

    The edge weights represent the conductances of the edges; if not specified
    (`edge_weight=None`), all edges have a conductance of 1.

    Denoting :math:`L` is the Laplacian matrix of the graph (with given edge 
    weights), the potential at the inner nodes are given by 
    
    Let :math:`L^{+}` be the pseudo inverse of the Laplacian matrix, i.e.
    
    .. math::
        L^{+}=\\sum_{i} \\frac{1}{\\lambda_i} u_i \\cdot u_i^\\top,
    
    where :math:`u_i` is a eigen vector of norm 1 for the eigen value
    :math:`\\lambda_i`, and where the sum goes through the non-zero eigen 
    values.

    The solution (potential at the graph nodes) is given by

    .. math::
        p = L^{+} \\cdot q,

    where :math:`q` is the source term (vector of entering fluxes at the graph nodes).

    This function uses the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.

    Note: it is recommended to pre-compute (first) eigen values and eigen vectors
    (and specify parameters `eigval` and `eigvec`).

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    q_nodes_dict : dict
        dictionary of entering flux at the graph nodes, the keys are the node
        labels and the values are the entering flux values
            
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance)

    k : int, optional
        number (max) of eigen values and eigen vectors (of the Laplacian
        matrix) to compute, the first `k` eigen values in ascending order 
        are considered;
        unused if `eigval` and `eigvec` are specified (not `None`);
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`

    eigval : 1d-array, optional
        array of shape (m, ), with m less than or equal to the number 
        of nodes in the graph, m first eigen values of the Laplacian 
        matrix, in ascending order, i.e. for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`;
        by default (`None`): the first `k` eigen values are computed

    eigvec : 2d-array, optional
        array of shape (n, m), where n is the number of nodes in the
        graph and m <= n, m first eigen vectors in columns (orthogonal 
        and of norm 1) corresponding to the eigen values `eigval`; 
        for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`;
        by default (`None`): the first `k` eigen vectors are computed

    kwargs : dict
        keyword arguments passed to the function 
        `scipy.sparse.linalg.eigsh` to compute the `k` first eigen values
        and eigen vectors (unused if `k >= G.number_of_nodes()`, in this 
        case, the function `scipy.linalg.eigh` is used); 
        note: the parameter `which`, if not given in `kwargs`, is set to 
        'SM' (smallest eigen values are considered) 

    Returns
    -------
    p_nodes_dict : dict
        dictionary of potential at all nodes in the graph, the keys are the node
        labels and the values are the potential values
    """
    if eigvec is None or eigval is None:
        eigval, eigvec = kn.tools.laplacian_eigs(G, edge_weight=edge_weight, k=k, **kwargs)

    # Set q vector (source term at the graph nodes, sorted by node labels)
    q = np.asarray([q_nodes_dict[k] for k in G.nodes()])

    # Solve the system
    p = (eigvec[:, 1:] * 1.0/eigval[1:]) @ eigvec[:, 1:].T @ q
    # # or:
    # p = np.sum([1/val * vec.dot(q) * vec for val, vec in zip(eigval[1:], eigvec[:, 1:].T)], axis=0)
    
    p_nodes_dict = {k: v for k, v in zip(G.nodes(), p)}

    return p_nodes_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def solve_flow_with_bc_inner_connected(
        G,
        pB_nodes_dict,
        qI_nodes_dict,
        edge_weight=None,
        return_entering_fluxes=True):
    """
    Solves the flow problem in a connected graph, with boundary condition (potential).

    Computes the potential at each node in the graph, given the boundary
    potential and the source term (entering fluxes) at the inner nodes.

    The potential at the boundary nodes is given by `pB_nodes_dict`, and the
    source term (entering fluxes) at the inner nodes is given by `qI_nodes_dict`.
    The boundary nodes B (keys of `pB_nodes_dict`) and the inner nodes I (keys of 
    `qI_nodes_dict`) must form a partition of all graph nodes (i.e. disjoint sets 
    with union equal to the set of all graph nodes). Moreover, the boundary nodes B 
    must be a non empty set, and the subgraph induced by the inner nodes I must be 
    connected (unless I is empty).

    The edge weights represent the conductances of the edges; if not specified
    (`edge_weight=None`), all edges have a conductance of 1.

    Denoting :math:`L` is the Laplacian matrix of the graph (with given edge 
    weights), the potential at the inner nodes are given by 
    
    .. math::
        p_I = {L_{II}}^{-1}\\cdot (q_I - L_{IB} p_B)
    
    where the submatrix :math:`L_{II}` is invertible provided that the subgraph
    induced by the nodes I is connected, and the entering fluxes at the boundary 
    nodes are given by 

    .. math::
        q_B = L_{BI}\\cdot p_I + L_{BB} p_B
    
    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    pB_nodes_dict : dict
        dictionary of potential at boundary nodes, the keys are the node
        labels and the values are the potential values

    qI_nodes_dict : dict
        dictionary of entering flux at inner nodes, the keys are the node
        labels and the values are the entering flux values
            
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance)
    
    return_entering_fluxes : bool, default: True
        if `True`, the entering flux at all nodes in the graph is returned

    Returns
    -------
    p_nodes_dict : dict
        dictionary of potential at all nodes in the graph, the keys are the node
        labels and the values are the potential values
    
    q_nodes_dict : dict, optional
        if `return_entering_fluxes=True`, dictionary of entering flux at all nodes 
        in the graph, the keys are the node labels and the values are the entering 
        flux values
    """
    # Set dictionary to convert node label to node index
    node_label2index = {u:i for i, u in enumerate(G.nodes())}
    # node_index2label = kn.utils.get_node_label2index(G) # equivalent

    B_nodes_label_list = pB_nodes_dict.keys()
    I_nodes_label_list = qI_nodes_dict.keys()

    B_nodes_index_list = [node_label2index[k] for k in B_nodes_label_list]
    I_nodes_index_list = [node_label2index[k] for k in I_nodes_label_list]

    if len(B_nodes_index_list) == 0:
        raise ValueError('Boundary nodes must be a non empty set.')
    
    if len(np.intersect1d(B_nodes_index_list, I_nodes_index_list)) > 0:
        raise ValueError('Boundary nodes and internal nodes must be disjoint sets.')

    if len(B_nodes_index_list) + len(I_nodes_index_list) != G.number_of_nodes():
        raise ValueError('Boundary nodes and internal nodes must cover all nodes in the graph.')

    if len(B_nodes_index_list) == G.number_of_nodes():
        # All nodes are boundary nodes, no inner nodes
        # "Sort" the dictionary to have the same order as the nodes (labels) in the graph

        # Potential at all nodes
        p_nodes_dict = {k: pB_nodes_dict[k] for k in G.nodes()}        

        if return_entering_fluxes:
            p = np.array(list(pB_nodes_dict.values()))
        
            # Compute entering flux at all nodes
            L = nx.laplacian_matrix(G, weight=edge_weight) # sparse matrix in CSR format
            q = L @ p
            q_nodes_dict = {k: q[k] for k in G.nodes()}

            return p_nodes_dict, q_nodes_dict

        return p_nodes_dict

    if not nx.is_connected(G.subgraph(I_nodes_label_list)):
        raise ValueError('Removing boundary nodes disconnect the graph, flow is not solved.')

    # Solve the flow problem: get pI (potential at inner nodes)
    pB = np.array(list(pB_nodes_dict.values()))
    qI = np.array(list(qI_nodes_dict.values()))

    L = nx.laplacian_matrix(G, weight=edge_weight) # sparse matrix in CSR format

    L_I = L[I_nodes_index_list, :]
    L_II = L_I[:, I_nodes_index_list]
    L_IB = L_I[:, B_nodes_index_list]

    pI = scipy.sparse.linalg.spsolve(L_II, qI - L_IB @ pB)

    # Set dictionary of potential at inner nodes
    pI_nodes_dict = {k: v for k, v in zip(I_nodes_label_list, pI)}

    # Concatenate dictionaries pI_nodes_dict and pB_nodes_dict
    p_nodes_dict = pI_nodes_dict.copy()
    p_nodes_dict.update(pB_nodes_dict)  
    # dict(**pB_nodes_dict, **pI_nodes_dict) # concatenate dictionaries (works if keys are strings)

    # "Sort" the dictionary to have the same order as the nodes (labels) in the graph
    p_nodes_dict = {k: p_nodes_dict[k] for k in G.nodes()}

    if return_entering_fluxes:
        # Solve the flow problem: get qB (entering flux at boundary nodes)
        L_BB = L[B_nodes_index_list, :][:, B_nodes_index_list]

        qB = L_IB.transpose() @ pI + L_BB @ pB

        # Set dictionary of entering flux at boundary nodes
        qB_nodes_dict = {k: v for k, v in zip(B_nodes_label_list, qB)}


        # Concatenate dictionaries qI_nodes_dict and qB_nodes_dict
        q_nodes_dict = qI_nodes_dict.copy()
        q_nodes_dict.update(qB_nodes_dict)  

        # "Sort" the dictionary to have the same order as the nodes (labels) in the graph
        q_nodes_dict = {k: q_nodes_dict[k] for k in G.nodes()}

        return p_nodes_dict, q_nodes_dict

    return p_nodes_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def solve_flow_with_bc(
        G,
        pB_nodes_dict,
        qI_nodes_dict,
        edge_weight=None,
        return_entering_fluxes=True):
    """
    Solves the flow problem in a connected graph, with boundary condition (potential).

    Computes the potential at each node in the graph, given the boundary
    potential and the source term (entering fluxes) at the inner nodes.

    The potential at the boundary nodes is given by `pB_nodes_dict`, and the
    source term (entering fluxes) at the inner nodes is given by `qI_nodes_dict`.
    The boundary nodes B (keys of `pB_nodes_dict`) and the inner nodes I (keys of 
    `qI_nodes_dict`) must form a partition of all graph nodes (i.e. disjoint sets 
    with union equal to the set of all graph nodes). Moreover, the boundary nodes B 
    must be a non empty set.
    
    Let G(I) the subgraph induced by the set of inner nodes I, and let
    I_1, ..., I_m the partition of the set I, such that G(I_1), ..., G(I_m) are the 
    connected components of G(I). For each subset I_k of I, let G_k be the connected 
    component of the subgraph induced by the union of I_k and B that contains the 
    nodes I_k. Let B_k be the nodes of B in G_k (some nodes in B may have been removed
    to have a connected graph, that is B_k may be not equal to B). Then, G_k = G(I_k, B_k) 
    is the subgraph induced by the inner nodes I_k and the boundary nodes B_k. 
    The flow problem is solved for each G_k, using the function 
    `solve_flow_with_bc_inner_connected`, providing the potentials p_I_k at the nodes I_k
    and (if desired) the fluxes q_B_k entering at the nodes B_k. The solution of the flow
    problem in the entire graph is then obtained by gathering the vectors p_I_k to get 
    the potentials p_I at the nodes I, and (if desired) by gathering the vectors q_B_k
    and summing the values at the common nodes, to get the flux q_B entering at the nodes B.

    The edge weights represent the conductances of the edges; if not specified
    (`edge_weight=None`), all edges have a conductance of 1.

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    pB_nodes_dict : dict
        dictionary of potential at boundary nodes, the keys are the node
        labels and the values are the potential values

    qI_nodes_dict : dict
        dictionary of entering flux at inner nodes, the keys are the node
        labels and the values are the entering flux values
            
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance)
    
    return_entering_fluxes : bool, default: True
        if `True`, the entering flux at all nodes in the graph is returned

    Returns
    -------
    p_nodes_dict : dict
        dictionary of potential at all nodes in the graph, the keys are the node
        labels and the values are the potential values
    
    q_nodes_dict : dict, optional
        if `return_entering_fluxes=True`, dictionary of entering flux at all nodes 
        in the graph, the keys are the node labels and the values are the entering 
        flux values
    """
    # Set dictionary to convert node label to node index
    node_label2index = {u:i for i, u in enumerate(G.nodes())}
    # node_index2label = kn.utils.get_node_label2index(G) # equivalent

    B_nodes_label_list = pB_nodes_dict.keys()
    I_nodes_label_list = qI_nodes_dict.keys()

    B_nodes_index_list = [node_label2index[k] for k in B_nodes_label_list]
    I_nodes_index_list = [node_label2index[k] for k in I_nodes_label_list]

    if len(B_nodes_index_list) == 0:
        raise ValueError('Boundary nodes must be a non empty set.')
    
    if len(np.intersect1d(B_nodes_index_list, I_nodes_index_list)) > 0:
        raise ValueError('Boundary nodes and internal nodes must be disjoint sets.')

    if len(B_nodes_index_list) + len(I_nodes_index_list) != G.number_of_nodes():
        raise ValueError('Boundary nodes and internal nodes must cover all nodes in the graph.')

    if len(B_nodes_index_list) == G.number_of_nodes():
        # All nodes are boundary nodes, no inner nodes
        # "Sort" the dictionary to have the same order as the nodes (labels) in the graph

        # Potential at all nodes
        p_nodes_dict = {k: pB_nodes_dict[k] for k in G.nodes()}        

        if return_entering_fluxes:
            p = np.array(list(pB_nodes_dict.values()))
        
            # Compute entering flux at all nodes
            L = nx.laplacian_matrix(G, weight=edge_weight) # sparse matrix in CSR format
            q = L @ p
            q_nodes_dict = {k: q[k] for k in G.nodes()}

            return p_nodes_dict, q_nodes_dict

        return p_nodes_dict

    # Sub-graph induced by inner nodes I
    G_sub = G.subgraph(I_nodes_label_list)
    
    if nx.is_connected(G_sub) == 1:
        # Solve flow on the entire graph
        return solve_flow_with_bc_inner_connected(
            G,
            pB_nodes_dict,
            qI_nodes_dict,
            edge_weight=edge_weight,
            return_entering_fluxes=return_entering_fluxes)

    # Initialize solution of node potentials
    p_nodes_dict = {k: 0.0 for k in G.nodes()}
    p_nodes_dict.update(pB_nodes_dict)

    if return_entering_fluxes:
        # Initialize solution of entering fluxes
        q_nodes_dict = {k: 0.0 for k in G.nodes()}
    
    for G_sub_nodes in nx.connected_components(G_sub):
        # -> G_sub_nodes : set of nodes I_i (forming a connected component of G_sub)
        # Get the entering fluxes at I_i
        qI_nodes_dict_i = {k: qI_nodes_dict[k] for k in G_sub_nodes}
        
        # Get one (first) node of I_i
        u0 = next(iter(G_sub_nodes))

        # Get the the subgraph G(I_i, B) induced by the union of I_i and B
        G_sub_nodes.update(set(B_nodes_label_list)) # add nodes from B
        G_i = G.subgraph(G_sub_nodes) # get the induced subgraph

        if nx.is_connected(G_i):
            pB_nodes_dict_i = pB_nodes_dict
        else:
            # if G_i is not connected, extract its connected component containing the nodes I_i 
            # (it suffices to get the component containing u0)
            for G_i_nodes in nx.connected_components(G_i):
                if u0 in G_i_nodes:
                    G_i = G_i.subgraph(G_i_nodes)
                    pB_nodes_dict_i = {k: v for k, v in pB_nodes_dict.items() if k in G_i_nodes}
                    break
        
        # Solve flow on G_i
        out = solve_flow_with_bc_inner_connected(
                G_i,
                pB_nodes_dict_i,
                qI_nodes_dict_i,
                edge_weight=edge_weight,
                return_entering_fluxes=return_entering_fluxes)
        
        if return_entering_fluxes:
            p_nodes_dict_i, q_nodes_dict_i = out
            
            # Update solution of entering fluxes
            for k, v in q_nodes_dict_i.items():
                q_nodes_dict[k] = q_nodes_dict[k] + v

        else:
            p_nodes_dict_i = out

        # Update solution of node potentials
        p_nodes_dict.update(p_nodes_dict_i)

    if return_entering_fluxes:
        return p_nodes_dict, q_nodes_dict

    return p_nodes_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def compute_abs_flow_along_edges(
        G,
        edge_weight=None,
        node_potential='p'):
    """
    Computes the absolute flows along edges in a graph.
    
    This function computes the absolute flows along each edge in a graph `G`, 
    given the edge conductances `w` (edge attribute) and the node potential `p` 
    (node attribute), based on the relation `q(u, v) = w(u, v) * (p(u) - p(v))`
    for an edge `(u, v)`

    Parameters
    ----------
    G : networkx.Graph
        graph
    
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance); 
        by default (`None`) : all edges have a weight of 1

    node_potential : str, default: 'p'
        name of the node attribute used as potential

    Returns
    -------
    edge_abs_flow_dict : dict
        dictionary of absolute flows along edges, the keys are the edges and 
        the values are the absolute flows
    """
    # Compute absolute flows along edges
    if edge_weight is None:
        edge_abs_flow_dict = {(u, v): np.abs(G.nodes[u][node_potential] - G.nodes[v][node_potential]) for u, v in G.edges()}
    else:
        edge_abs_flow_dict = {(u, v): np.abs(G.edges[u, v][edge_weight] * (G.nodes[u][node_potential] - G.nodes[v][node_potential])) for u, v in G.edges()}

    return edge_abs_flow_dict    
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def compute_directed_graph_of_flow(
        G,
        edge_weight=None,
        node_potential='p',
        edge_flow='q'):
    """
    Computes a directed graph of flows.
    
    Given a graph `G` with edge conductances `w` (edge attribute) and node potential `p` 
    (node attribute), this function returns a directed graph `G_dir`, with the same edges 
    as in `G` but directed according to flow direction, with edge flows `q` (edge attribute), 
    based on the relation `q(u, v) = - w(u, v) * (p(u) - p(v))` for an edge `(u, v)`.

    Parameters
    ----------
    G : networkx.Graph
        graph
    
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance); 
        by default (`None`) : all edges have a weight of 1

    node_potential : str, default: 'p'
        name of the node attribute used as potential

    edge_flow : str, default: 'q'
        name of the edge attribute used to store the (positive) flow on edges
        of the output directed graph

    Returns
    -------
    G_dir : networkx.DiGraph
        directed graph, obtained by conversion of `G` (with the method `to_directed`), and where
        only the edges with positive (or zero) flow have been kept, these flows are stored as an
        edge attribute named `edge_flow`
    """
    # Convert G to a directed graph (copy)
    G_dir = G.to_directed()
    # Note : for an edge `(u, v)` in `G`: the two edges `(u, v)` and `(v, u)` are in `G_dir`

    # Compute flows along edges
    if edge_weight is None:
        edge_flow_dict = {(u, v): G_dir.nodes[u][node_potential] - G_dir.nodes[v][node_potential] for u, v in G_dir.edges()}
    else:
        edge_flow_dict = {(u, v): G_dir.edges[u, v][edge_weight] * (G_dir.nodes[u][node_potential] - G_dir.nodes[v][node_potential]) for u, v in G_dir.edges()}

    # Set edge flow as edge attribute in `G_dir`
    nx.set_edge_attributes(G_dir, edge_flow_dict, edge_flow)

    # Remove edges with negative flows
    edgelist_to_remove = {k for k, v in edge_flow_dict.items() if v < 0}
    # edgelist_to_remove = {k for k, v in nx.get_edge_attributes(G_dir, edge_flow).items() if v < 0}
    G_dir.remove_edges_from(edgelist_to_remove)

    return G_dir
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def equivalent_conductance(
        G, 
        pair_nodes_list, 
        edge_weight=None, 
        k=None, 
        eigval=None, 
        eigvec=None, 
        **kwargs):
    """
    Computes the equivalent conductance between pairs of nodes in a connected graph.

    Let `w(e)` the conductance of the edge `e` where `w` is given by 
    `edge_weight` (`w(e)=1` for any edge if not specified). This function
    computes the equivalent conductance between the two nodes given by 
    `pair_nodes_list[i]`, for all i, by using (an approximation of) the pseudo 
    inverse of the Laplacian matrix of the graph, which is determined by the 
    (first) eigen values and eigen vectors of the Laplacian matrix.

    Let :math:`L^{+}` be the pseudo inverse of the Laplacian matrix, i.e.
    
    .. math::
        L^{+}=\\sum_{i} \\frac{1}{\\lambda_i} u_i \\cdot u_i^\\top,
    
    where :math:`u_i` is a eigen vector of norm 1 for the eigen value
    :math:`\\lambda_i`, and where the sum goes through the non-zero eigen 
    values.

    Then, for a pair of nodes :math:`(a, b)`, with :math:`q=\\delta_a-\\delta_b`
    where :math:`\\delta_a(u) = 1` if :math:`u=a` and :math:`\\delta_a(u) = 0`
    otherwise, the equivalent conductance :math:`w_{eq}(a, b)` between 
    :math:`a` and :math:`b` satisfies
    
    .. math::
        w_{eq}(a, b)^{-1} = q^\\top \\cdot L^{+}\\cdot q

    i.e.

    .. math::
        w_{eq}(a, b)^{-1} = \\sum_{i} \\frac{1}{\\lambda_i} (u_i^\\top \\cdot q)^2
        
    This function uses the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.

    Note: it is recommended to pre-compute (first) eigen values and eigen vectors
    (and specify parameters `eigval` and `eigvec`).

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    pair_nodes_list : list
        list of pair(s) of nodes (labels) in the graph `G`:

        - `pair_nodes_list[i] = [u1, u2]`, where `u1`, `u2` are two \
        nodes (labels) in the graph
    
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance); 
        unused if `eigval` and `eigvec` are specified (not `None`)
        by default (`None`) : all edges have a weight of 1

    k : int, optional
        number (max) of eigen values and eigen vectors (of the Laplacian
        matrix) to compute, the first `k` eigen values in ascending order 
        are considered;
        unused if `eigval` and `eigvec` are specified (not `None`);
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`

    eigval : 1d-array, optional
        array of shape (m, ), with m less than or equal to the number 
        of nodes in the graph, m first eigen values of the Laplacian 
        matrix, in ascending order, i.e. for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`;
        by default (`None`): the first `k` eigen values are computed

    eigvec : 2d-array, optional
        array of shape (n, m), where n is the number of nodes in the
        graph and m <= n, m first eigen vectors in columns (orthogonal 
        and of norm 1) corresponding to the eigen values `eigval`; 
        for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`;
        by default (`None`): the first `k` eigen vectors are computed

    kwargs : dict
        keyword arguments passed to the function 
        `scipy.sparse.linalg.eigsh` to compute the `k` first eigen values
        and eigen vectors (unused if `k >= G.number_of_nodes()`, in this 
        case, the function `scipy.linalg.eigh` is used); 
        note: the parameter `which`, if not given in `kwargs`, is set to 
        'SM' (smallest eigen values are considered) 

    Returns
    -------
    weq : 1d-array of floats
        1d-array of same length as the length of the list `pair_nodes_list`:

        - `weq[i]` : equivalent conductance between the two nodes \
        `pair_nodes_list[i]`
    """
    if eigvec is None or eigval is None:
        eigval, eigvec = kn.tools.laplacian_eigs(G, edge_weight=edge_weight, k=k, **kwargs)

    # Set dictionary to convert node label to node index
    node_label2index = {k:i for i, k in enumerate(G.nodes())}
    # node_label2index = kn.utils.get_node_label2index_dict(G) # equivalent

    t = 1.0 / eigval[1:]
    
    weq = np.full((len(pair_nodes_list),), np.nan)
    for i, (u_in, u_out) in enumerate(pair_nodes_list):
        i_in = node_label2index[u_in]  # index of inlet node
        i_out = node_label2index[u_out] # index of outlet node
        weq[i] = np.sum(t*(eigvec[i_in, 1:] - eigvec[i_out, 1:])**2)
    
    weq = 1.0 / weq

    # # Equiv.
    # # ------
    # # Psendo inverse (approximation) of the Laplacian matrix
    # Lpinv = (eigvec[:,1:] * 1.0/eigval[1:]) @ eigvec[:,1:].T
    # # Lpinv = eigvec[:,1:] @ np.diag(1.0/eigval[1:]) @ eigvec[:,1:].T # equiv
    # # Lpinv = np.sum([1/eigval[i] * np.outer(eigvec[:, i], eigvec[:, i]) for i in range(1, len(eigval))], axis=0) # equiv

    # n = G.number_of_nodes()

    # weq = np.full((len(pair_nodes_list),), np.nan)
    # for i, (u_in, u_out) in enumerate(pair_nodes_list):
    #     # Set source term correpsonding to flux of 1 at inlet node (u_in) and flux of -1 at outlet node (u_out)  
    #     qext = np.zeros(n)
    #     qext[node_label2index[u_in]] = 1
    #     qext[node_label2index[u_out]] = -1
    #     # Compute equivalent conductance between inlet and outlet nodes
    #     weq[i] = 1.0 / (qext @ Lpinv @ qext)

    #     # p = Lpinv @ qext # solve L p = qext, p potential at nodes
    #     # pdiff = qext @ p # get potential difference between inlet and outlet nodes
    #     # weq[i] = 1.0/pdiff # equivalent conductance
    #     # # req[i] = 1.0/weq[i]  # equivalent resistance

    return weq
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def equivalent_conductance_sets(
        G, 
        pair_node_sets_list, 
        edge_weight=None, 
        k=None, 
        eigval=None, 
        eigvec=None, 
        **kwargs):
    """
    Computes the equivalent conductance between pairs of disjoint node sets in a connected graph.

    The definition of the equivlalent conductance between two disjoint sets of nodes
    is based on the constraint that the difference between the average node potential
    over the first set and the average node potential over the second set is fixed.

    Let `w(e)` the conductance of the edge `e` where `w` is given by 
    `edge_weight` (`w(e)=1` for any edge if not specified). This function
    computes the equivalent conductance between the two disjoint sets of nodes given by 
    `pair_node_sets_list[i]`, for all i, by using (an approximation of) the pseudo 
    inverse of the Laplacian matrix of the graph, which is determined by the 
    (first) eigen values and eigen vectors of the Laplacian matrix.

    Let :math:`L^{+}` be the pseudo inverse of the Laplacian matrix, i.e.
    
    .. math::
        L^{+}=\\sum_{i} \\frac{1}{\\lambda_i} u_i \\cdot u_i^\\top,
    
    where :math:`u_i` is a eigen vector of norm 1 for the eigen value
    :math:`\\lambda_i`, and where the sum goes through the non-zero eigen 
    values.

    Then, for a pair of disjoint node sets :math:`(A, B)`, 
    with :math:`q=1/|A|\\delta_A-1/|B|\\delta_B`
    where :math:`\\delta_A(u) = 1` if :math:`u\\in A` and :math:`\\delta_A(u) = 0`
    otherwise, the equivalent conductance :math:`w_{eq}(A, B)` between 
    :math:`A` and :math:`B` is defined as
    
    .. math::
        w_{eq}(A, B)^{-1} = q^\\top \\cdot L^{+}\\cdot q

    i.e.

    .. math::
        w_{eq}(A, B)^{-1} = \\sum_{i} \\frac{1}{\\lambda_i} (u_i^\\top \\cdot q)^2
        
    This function uses the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.
    
    Note: it is recommended to pre-compute (first) eigen values and eigen vectors
    (and specify parameters `eigval` and `eigvec`).

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    pair_node_sets_list : list
        list of pair(s) of disjoint sets of nodes (labels) in the graph `G`:

        - `pair_nodes_list[i] = [A1, A2]`, where `A1`, `A2` are two \
        disjoint sets of nodes (labels) in the graph
    
    edge_weight : str, optional
        name of the edge attribute used as weight (conductance); 
        unused if `eigval` and `eigvec` are specified (not `None`)
        by default (`None`) : all edges have a weight of 1

    k : int, optional
        number (max) of eigen values and eigen vectors (of the Laplacian
        matrix) to compute, the first `k` eigen values in ascending order 
        are considered;
        unused if `eigval` and `eigvec` are specified (not `None`);
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`

    eigval : 1d-array, optional
        array of shape (m, ), with m less than or equal to the number 
        of nodes in the graph, m first eigen values of the Laplacian 
        matrix, in ascending order, i.e. for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`;
        by default (`None`): the first `k` eigen values are computed

    eigvec : 2d-array, optional
        array of shape (n, m), where n is the number of nodes in the
        graph and m <= n, m first eigen vectors in columns (orthogonal 
        and of norm 1) corresponding to the eigen values `eigval`; 
        for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`;
        by default (`None`): the first `k` eigen vectors are computed

    kwargs : dict
        keyword arguments passed to the function 
        `scipy.sparse.linalg.eigsh` to compute the `k` first eigen values
        and eigen vectors (unused if `k >= G.number_of_nodes()`, in this 
        case, the function `scipy.linalg.eigh` is used); 
        note: the parameter `which`, if not given in `kwargs`, is set to 
        'SM' (smallest eigen values are considered) 

    Returns
    -------
    weq : 1d-array of floats
        1d-array of same length as the length of the list `pair_node_sets_list`:

        - `weq[i]` : equivalent conductance between the two disjoint set of nodes \
        `pair_node_sets_list[i]`
    """
    # Set dictionary to convert node label to node index
    node_label2index = {k:i for i, k in enumerate(G.nodes())}
    # node_label2index = kn.utils.get_node_label2index_dict(G) # equivalent

    # Convert node label to node index
    pair_node_index_sets_list = [[[node_label2index[k] for k in A], [node_label2index[k] for k in B]] for A, B in pair_node_sets_list]

    # Check
    for A_index, B_index in pair_node_index_sets_list:
        if len(np.unique(A_index)) != len(A_index) or len(np.unique(B_index)) != len(B_index):
            raise ValueError('A set of nodes contains duplicated nodes')
        if len(np.intersect1d(A_index, B_index)):
            raise ValueError('A pair of sets of nodes is not disjoint (non empty intersection)')

    if eigvec is None or eigval is None:
        eigval, eigvec = kn.tools.laplacian_eigs(G, edge_weight=edge_weight, k=k, **kwargs)
    
    t = 1.0 / eigval[1:]
    
    weq = np.full((len(pair_node_index_sets_list),), np.nan)
    for i, (A_index, B_index) in enumerate(pair_node_index_sets_list):
        weq[i] = np.sum(t * (eigvec[A_index, 1:].mean(axis=0) - eigvec[B_index, 1:].mean(axis=0))**2)

    # # Equiv.    
    # weq = np.full((len(pair_node_index_sets_list),), np.nan)
    # for i, (A_index, B_index) in enumerate(pair_node_index_sets_list):
    #     n_A = len(A_index)
    #     n_B = len(B_index)
    #     qext = np.zeros(G.number_of_nodes())
    #     for k in A_index:
    #         qext[k] = 1.0/n_A
    #     for k in B_index:
    #         qext[k] = -1.0/n_B
    #     weq[i] = qext @ eigvec[:, 1:] @ (1.0/eigval[1:] * (eigvec[:, 1:].T @ qext))

    weq = 1.0 / weq

    return weq
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_conductance_exponent(
        G, 
        npairs,
        nclasses=21,
        class_in_log_scale=True,
        data_points_removed_first_fraction=0.66,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        edge_weight=None, 
        k=None, 
        eigval=None, 
        eigvec=None,
        return_poly_fit_params=True,
        return_poly_fit_params_cov=True,
        return_index_used_for_fit=True,
        return_dist_mean=True,
        return_weq_mean=True,
        return_nb_points_per_class=True,
        return_class_lim=True,
        return_dist_full=False,
        return_weq_full=False,
        return_class_id_full=False,
        return_pair_nodes_list=False,
        seed=None,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True,
        plot_full_data_points=True,
        **kwargs):
    """
    Computes the conductance exponent (also called resistance exponent) of a graph.

    This function estimates the equivalent conductance (or resistance) for several 
    pairs of nodes, randomly selected; then, assuming the relationship
    
    .. math::
        \\omega_{eq} \\propto r^{-d_{\\Omega}}
    
    or

    .. math::
        R_{eq} \\propto r^{d_{\\Omega}}

    where :math:`\\omega_{eq}` (resp. :math:`R_{eq}`) is the equivalent conductance
    (resp. equivalent resistance) between two nodes, and :math:`r` the Euclidean 
    distance between the two nodes, the exponent (called resistance exponent or 
    conductance exponent) :math:`d_{\\Omega}` is obtained by fitting 
    a line on the log-log plot of :math:`\\omega_{eq}` as function of :math:`r`.

    This function uses the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.

    Note: it is recommended to pre-compute (first) eigen values and eigen vectors
    (and specify parameters `eigval` and `eigvec`).

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    npairs : int
        number of pairs of nodes to select
    
    nclasses : int, default: 21
        number of classes for distances; let r(u, v) the Euclidean distance 
        between the nodes u and v; let rmin and rmax the minimum and maximum
        respectively of r(u,v) over all selected pairs of nodes (u, v); the 
        interval [rmin, rmax] is divided into `nclasses` sub-intervals (classes)
        of same length (in log scale if `class_in_log_scale=True`); then
        each pair of nodes is assigned to one class according to the distance
        between the two nodes; mean distance and mean equivalent conductance 
        on each class will then be computed

    class_in_log_scale : bool, default: True
        - if `True`: the classes of distances are set in log scale
        - if `False`: the classes of distances are set in ususal scale
        
    data_points_removed_first_fraction : float, default : 0.66
        see `data_points_removed_last_fraction`

    data_points_removed_last_fraction : float, default : 0.0
        `data_points_removed_first_fraction` and `data_points_removed_last_fraction` are
        positive numbers in (0, 1); sequences of mean distances and mean 
        equivalent conductances (according to the classes determined by 
        `nclasses`), constitute the data points; 
        the fraction `data_points_removed_first_fraction`, resp.
        `data_points_removed_last_fraction`, at the beginning, resp. end, of the
        data points are removed before doing the fit (line on the log-log plot);
        this allows to deal with the "extreme" data points

    confidence_level : float, default: 0.95
        confidence level, float in the interval (0, 1), to compute the 
        uncertainty for the line fitting (and for the conductance exponent)

    edge_weight : str, optional
        name of the edge attribute used as weight (conductance); 
        unused if `eigval` and `eigvec` are specified (not `None`)
        by default (`None`) : all edges have a weight of 1

    k : int, optional
        number (max) of eigen values and eigen vectors (of the Laplacian
        matrix) to compute, the first `k` eigen values in ascending order 
        are considered;
        unused if `eigval` and `eigvec` are specified (not `None`);
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`

    eigval : 1d-array, optional
        array of shape (m, ), with m less than or equal to the number 
        of nodes in the graph, m first eigen values of the Laplacian 
        matrix, in ascending order, i.e. for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`;
        by default (`None`): the first `k` eigen values are computed

    eigvec : 2d-array, optional
        array of shape (n, m), where n is the number of nodes in the
        graph and m <= n, m first eigen vectors in columns (orthogonal 
        and of norm 1) corresponding to the eigen values `eigval`; 
        for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`;
        by default (`None`): the first `k` eigen vectors are computed

    return_poly_fit_params : bool, default: True
        if `True`, the array (shape (2, )) of parameters of the fitted 
        polynom (line) is returned

    return_poly_fit_params_cov : bool, default: True
        if `True`, the array (shape (2, 2)) of parameters covariance of the 
        fitted polynom (line) is returned
    
    return_index_used_for_fit: bool, default: True
        if `True`, the starting (included) and ending (excluded) indices of the sequence 
        of data points used for fitting is returned

    return_dist_mean : bool, default: True
        if `True`, the array of mean distances (in each class) is returned
        (mean over all pair of nodes in one class, for each class)

    return_weq_mean : bool, default: True
        if `True`, the array of mean equivalent conductances (in each class) 
        is returned (mean over all pair of nodes in one class, for each class)

    return_nb_points_per_class : bool, default: True
        if `True`, number of points (pairs) per class is returned

    return_class_lim : bool, default: True
        if `True`, array of class bounds is returned

    return_dist_full : bool, default: False
        if `True`, the array of all distances is returned

    return_weq_full : bool, default: False
        if `True`, the array of all equivalent conductances is returned

    return_class_id_full : bool, default: False
        if `True`, the array of class id of all points (pairs) is returned

    return_pair_nodes_list : bool, default: False
        if `True`, the list of selected pairs of nodes (labels) is returned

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

    plot_full_data_points : bool, default: True
        used if `make_plot=True`, indicates if full data points (pairs) are
        displayed on the plot

    kwargs : dict
        keyword arguments passed to the function 
        `scipy.sparse.linalg.eigsh` to compute the `k` first eigen values
        and eigen vectors (unused if `k >= G.number_of_nodes()`, in this 
        case, the function `scipy.linalg.eigh` is used); 
        note: the parameter `which`, if not given in `kwargs`, is set to 
        'SM' (smallest eigen values are considered) 

    Returns
    -------
    out_dict : dict
        dictionary with the following keys / values:
        
        - dOmega : float
            conductance exponent (or resistance exponent)
    
        - dOmega_delta : float
            uncertainty for conductance exponent, the interval 
            `dOmega +/- dOmega_delta` corresponds to the confidence interval 
            at a confidence level `confidence_level` derived from Gaussian 
            distribution

        - confidence_level : float
            confidence level used to compute the uncertainty for the line fitting 
            
        - poly_fit_params : array of shape (2, ), optional
            returned if `return_poly_fit_params=True`:
            array of parameters of the fitted polynom (line); in particular:
            `dOmega = -poly_fit_params[0]`

        - poly_fit_params_cov : array of shape (2, 2), optional
            returned if `return_poly_fit_params_cov=True`:
            array (shape (2, 2)) of parameters covariance of the fitted polynom 
            (line); in particular: with
            `dOmega_delta = scipy.stats.norm.ppf((1+confidence_level)/2) * np.sqrt(poly_fit_params_cov[0, 0])`
        
        - index_used_for_fit : list of two ints, optional
            returned if `return_index_used_for_fit=True`:
            starting (included) index and ending (excluded) index of the sequence of
            data points used for fitting

        - dist_mean : 1d-array of shape (nclasses,), optional
            returned if `return_dist_mean=True`:
            array of mean on each class of Euclidean distances between the 
            two nodes of the selected pair of nodes

        - weq_mean : 1d-array of shape (nclasses,), optional
            returned if `return_weq_mean=True`:
            array of mean on each class of equivalent conductance for the
            selected pair of nodes

        - nb_points_per_class : 1d-array of shape (nclasses,), optional
            returned if `return_nb_points_per_class=True`:
            array of number of points (pairs) in each class

        - class_lim : 1d-array of shape (nclasses+1,), optional
            returned if `return_class_lim=True`:
            array of class limits: increasing float numbers determining the
            classes

        - dist_full : 1d-array of shape (npairs,), optional
            returned if `return_dist_full=True`:
            array of Euclidean distances between the two nodes of all selected 
            pair of nodes

        - weq_full : 1d-array of shape (npairs,), optional
            returned if `return_weq_full=True`:
            array of equivalent conductances between the two nodes of all selected 
            pair of nodes (corresponding to distances in `dist_full`)

        - class_id_full : 1d-array of shape (npairs, ), optional
            returned if `return_class_id_full=True`:
            array of class id (int in (0, ..., nclass-1)) of all points (pairs)

        - pair_nodes_list : list of length npairs, optional
            returned if `return_pair_nodes_list=True`:
            list of selected pairs of nodes (labels) in the graph `G`:

            - `pair_nodes_list[i] = [u1, u2]`, where `u1`, `u2` are two \
            nodes (labels) in the graph
    """
    if seed is not None:
        np.random.seed(seed)
    
    if nclasses < 1:
        print('No class!')
        return
    
    if npairs < nclasses:
        print(f'Two few pairs ({npairs}, less than number of classes ({nclasses}))')
        return
    
    # Set dictionary to convert node index to node label
    node_index2label = {i:u for i, u in enumerate(G.nodes())}
    # node_index2label = kn.utils.get_node_index2label(G) # equivalent

    n_nodes = G.number_of_nodes()
    pair_index_list = [np.random.choice(n_nodes, size=2, replace=False) for _ in range(npairs)]
    pair_nodes_list = [(node_index2label[i], node_index2label[j]) for i, j in pair_index_list]
 
    # Compute the Euclidean distance between the two nodes for each pair
    dist_full = np.asarray([np.asarray(G.nodes[x]['pos']) - np.asarray(G.nodes[y]['pos']) for x, y in pair_nodes_list])
    dist_full = np.sqrt(np.sum(dist_full**2, axis=1))
    
    # Compute the equivalent conductance between the two nodes for each pair
    if verbose > 0:
        if eigvec is None or eigval is None:
            print(f'Compute Laplacian pseudo inverse and equivalent conductance ({npairs} pair of nodes)')
        else:
            print(f'Compute equivalent conductance ({npairs} pair of nodes) (Laplacian pseudo inverse pre-computed)')
    
    t1_all = time.time()
    weq_full = kn.tools.equivalent_conductance(G, pair_nodes_list, edge_weight=edge_weight, k=k, eigval=eigval, eigvec=eigvec, **kwargs)
    t2_all = time.time()
    if verbose > 0:
        print(f'Total elapsed time (w_eq for pair of nodes): {t2_all-t1_all:.2f} sec')

    if verbose > 0:
        print(f'Divide distances into classes, and compute mean on each class (of distance and of equivalent conductance)')
    
    rmin = dist_full.min()
    rmax = dist_full.max()
    if class_in_log_scale:
        class_lim = np.linspace(np.log10(rmin), np.log10(rmax), nclasses+1)
        class_id_full = np.digitize(np.log10(dist_full), class_lim) - 1
    else:
        class_lim = np.linspace(rmin, rmax, nclasses+1)
        class_id_full = np.digitize(dist_full, class_lim) - 1

    nb_points_per_class = np.asarray([np.sum(class_id_full == i) for i in range(nclasses)])

    # dist_mean = np.asarray([np.mean(dist_full[class_id_full == i]) for i in range(nclasses)])
    # weq_mean = np.asarray([np.mean(weq_full[class_id_full == i]) for i in range(nclasses)])

    dist_mean = np.full(nclasses, np.nan)
    weq_mean = np.full(nclasses, np.nan)
    for i in range(nclasses):
        if nb_points_per_class[i] > 0:
            dist_mean[i] = np.mean(dist_full[class_id_full==i])    
            weq_mean[i] = np.mean(weq_full[class_id_full==i])    
    
    if verbose > 0:
        print(f'Compute conductance exponent (line fitting on log-log plot of equivalent conductance as function of distance)')

    # Compute conductance exponent (line fitting on log-log plot of equivalent conductance as function of distance)
    # -------------------------------------------------------------------------------------------------------------
    # Data (all)
    x_all = dist_mean
    y_all = weq_mean

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get conductance exponent dOmega, and dOmega_delta
    if poly_fit_params is not None:
        dOmega = - poly_fit_params[0] # - slope
        fit_ok = True
    else:
        dOmega = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        dOmega_delta = t * np.sqrt(poly_fit_params_cov[0, 0]) # slope_delta
    else:
        dOmega_delta = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_conductance_exponent(
            x_all, y_all, x, y, dist_full, weq_full, class_id_full, nb_points_per_class, dOmega, dOmega_delta, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale, plot_full_data_points=plot_full_data_points)

    # Set output dictionary
    out_dict = {'dOmega': dOmega, 'dOmega_delta': dOmega_delta, 'confidence_level': confidence_level}

    if return_poly_fit_params:
        out_dict['poly_fit_params'] = poly_fit_params

    if return_poly_fit_params_cov:
        out_dict['poly_fit_params_cov'] = poly_fit_params_cov

    if return_index_used_for_fit:
        out_dict['index_used_for_fit'] = [n1, n2]

    if return_dist_mean:
        out_dict['dist_mean'] = dist_mean

    if return_weq_mean:
        out_dict['weq_mean'] = weq_mean

    if return_nb_points_per_class:
        out_dict['nb_points_per_class'] = nb_points_per_class

    if return_class_lim:
        out_dict['class_lim'] = class_lim

    if return_dist_full:
        out_dict['dist_full'] = dist_full

    if return_weq_full:
        out_dict['weq_full'] = weq_full

    if return_class_id_full:
        out_dict['class_id_full'] = class_id_full

    if return_pair_nodes_list:
        out_dict['pair_nodes_list'] = pair_nodes_list

    return out_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def graph_conductance_exponent_update(
        out_dict,
        nclasses=21,
        class_in_log_scale=True,
        data_points_removed_first_fraction=0.33,
        data_points_removed_last_fraction=0.0,
        confidence_level=0.95,
        verbose=1,
        make_plot=True,
        plot_in_log_scale=True,
        plot_full_data_points=True):
    """
    Updates the fit (power law) for the conductance exponent.

    It is assumed that the function `graph_conductance_exponent` has 
    already been run, and that the output dictionary `out_dict` contains the
    keys `dist_full`, `weq_full`; 
    the fit is updated by changing the classes and / or the fractions of 
    data points removed at the beginning and end of the sequences of data points.

    See function `graph_conductance_exponent` for details.

    Note: this function operates inplace on the `out_dict` dictionary (it is
    updated and returned).

    Parameters
    ----------
    out_dict : dict
        output dictionary of the function `graph_conductance_exponent`;
        the dictionary should contain the key `xxx`

    nclasses : int, default: 21
        number of classes for distances; let r(u, v) the Euclidean distance 
        between the nodes u and v; let rmin and rmax the minimum and maximum
        respectively of r(u,v) over all selected pairs of nodes (u, v); the 
        interval [rmin, rmax] is divided into `nclasses` sub-intervals (classes)
        of same length (in log scale if `class_in_log_scale=True`); then
        each pair of nodes is assigned to one class according to the distance
        between the two nodes; mean distance and mean equivalent conductance 
        on each class will then be computed

    class_in_log_scale : bool, default: True
        - if `True`: the classes of distances are set in log scale
        - if `False`: the classes of distances are set in ususal scale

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

    plot_full_data_points : bool, default: True
        used if `make_plot=True`, indicates if full data points (pairs) are
        displayed on the plot

    Returns
    -------
    out_dict : dict
        updated output dictionary
    """
    if 'dist_full' not in out_dict.keys() or \
        'weq_full' not in out_dict.keys():
        raise ValueError('The input dictionary `out_dict` should contain the keys `dist_full` and `weq_full`')

    if nclasses < 1:
        print('No class!')
        return
    
    dist_full = out_dict['dist_full']
    weq_full = out_dict['weq_full']

    npairs = len(dist_full)
    if npairs < nclasses:
        print(f'Two few pairs ({npairs}, less than number of classes ({nclasses}))')
        return
    
    if verbose > 0:
        print(f'Divide distances into classes, and compute mean on each class (of distance and of equivalent conductance)')
    
    rmin = dist_full.min()
    rmax = dist_full.max()
    if class_in_log_scale:
        class_lim = np.linspace(np.log10(rmin), np.log10(rmax), nclasses+1)
        class_id_full = np.digitize(np.log10(dist_full), class_lim) - 1
    else:
        class_lim = np.linspace(rmin, rmax, nclasses+1)
        class_id_full = np.digitize(dist_full, class_lim) - 1

    nb_points_per_class = np.asarray([np.sum(class_id_full == i) for i in range(nclasses)])

    # dist_mean = np.asarray([np.mean(dist_full[class_id_full == i]) for i in range(nclasses)])
    # weq_mean = np.asarray([np.mean(weq_full[class_id_full == i]) for i in range(nclasses)])

    dist_mean = np.full(nclasses, np.nan)
    weq_mean = np.full(nclasses, np.nan)
    for i in range(nclasses):
        if nb_points_per_class[i] > 0:
            dist_mean[i] = np.mean(dist_full[class_id_full==i])    
            weq_mean[i] = np.mean(weq_full[class_id_full==i])    
    
    if verbose > 0:
        print(f'Compute conductance exponent (line fitting on log-log plot of equivalent conductance as function of distance)')

    # Compute conductance exponent (line fitting on log-log plot of equivalent conductance as function of distance)
    # -------------------------------------------------------------------------------------------------------------
    # Data (all)
    x_all = dist_mean
    y_all = weq_mean

    poly_fit_params, poly_fit_params_cov, x, y, n1, n2 = kn.tools._loglog_fit(x_all, y_all, data_points_removed_first_fraction, data_points_removed_last_fraction, verbose=verbose)

    # Get conductance exponent dOmega, and dOmega_delta
    if poly_fit_params is not None:
        dOmega = - poly_fit_params[0] # - slope
        fit_ok = True
    else:
        dOmega = np.nan
        fit_ok = False
    
    if poly_fit_params_cov is not None:
        t = scipy.stats.norm.ppf((1+confidence_level)/2)
        dOmega_delta = t * np.sqrt(poly_fit_params_cov[0, 0]) # slope_delta
    else:
        dOmega_delta = np.nan

    # Make plot (if needed)
    if make_plot:
        plot_fit_conductance_exponent(
            x_all, y_all, x, y, dist_full, weq_full, class_id_full, nb_points_per_class, dOmega, dOmega_delta, confidence_level, poly_fit_params, 
            plot_fit=fit_ok, plot_in_log_scale=plot_in_log_scale, plot_full_data_points=plot_full_data_points)

    # Update output dictionary
    out_dict['dOmega'] = dOmega
    out_dict['dOmega_delta'] = dOmega_delta
    out_dict['confidence_level'] = confidence_level

    if 'poly_fit_params' in out_dict.keys():
        out_dict['poly_fit_params'] = poly_fit_params

    if 'poly_fit_params_cov' in out_dict.keys():
        out_dict['poly_fit_params_cov'] = poly_fit_params_cov

    if 'index_used_for_fit' in out_dict.keys():
        out_dict['index_used_for_fit'] = [n1, n2]

    if 'dist_mean' in out_dict.keys():
        out_dict['dist_mean'] = dist_mean

    if 'weq_mean' in out_dict.keys():
        out_dict['weq_mean'] = weq_mean

    if 'nb_points_per_class' in out_dict.keys():
        out_dict['nb_points_per_class'] = nb_points_per_class

    if 'class_lim' in out_dict.keys():
        out_dict['class_lim'] = class_lim

    if 'class_id_full' in out_dict.keys():
        out_dict['class_id_full'] = class_id_full

    return out_dict
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def plot_fit_conductance_exponent(
        x_all,
        y_all,
        x,
        y,
        x_full,
        y_full,
        class_id_full,
        nb_points_per_class,
        dOmega,
        dOmega_delta,
        confidence_level,
        poly_fit_params,
        plot_fit=True,
        plot_in_log_scale=True,
        plot_full_data_points=True):
    """
    Makes the plot (in current axis figure) of the data points and fitted curve for conductance exponent (power law).

    Parameters
    ----------
    x_all : array of floats
        x-coordinates of all data points (classes)

    y_all : array of floats
        y-coordinates of all data points (classes)

    x : array of floats
        x-coordinates of data points used for fitting (a subset of `x_all`)
    
    y : array of floats
        y-coordinates of data points used for fitting (a subset of `y_all`)

    x_full : array of floats
        x-coordinates of single data points ("full", before making the classes)
    
    y_full : array of floats
        y-coordinates of single data points ("full", before making the classes)

    class_id_full : array of ints
        class id of single data points ("full", id of the class to which each 
        data point belongs)
    
    nb_points_per_class : array of ints
        number of data points per classes, could be calculated by
        `nb_points_per_class = np.asarray([np.sum(class_id_full == i) for i in range(nclasses)])`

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

    plot_full_data_points : bool, default: True
        indicates if full data points (pairs) are displayed on the plot

    Returns
    -------
    None
    """
    dOmega_lim_min = dOmega - dOmega_delta
    dOmega_lim_max = dOmega + dOmega_delta
    
    nclasses = len(x_all)

    # Estimation with the fitted line
    if plot_fit:
        xx = np.linspace(x.min(), x.max(), 200)
        yy = np.power(10, poly_fit_params[0] * np.log10(xx) + poly_fit_params[1])

        xx_all = np.linspace(np.nanmin(x_all), np.nanmax(x_all), 200)
        yy_all = np.power(10, poly_fit_params[0] * np.log10(xx_all) + poly_fit_params[1])

    # Plot parameters
    xlabel = '$r$ : distance'
    ylabel = r'$\omega_{eq}$ : equivalent conductance'

    title = r'$\omega_{eq}\propto r^{-d_{\Omega}}$' + r', $d_{\Omega}$' + f'={dOmega:.5f} in [{dOmega_lim_min:.5f}, {dOmega_lim_max:.5f}] [{100*confidence_level:.2g}% - inter.]'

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
    if plot_full_data_points:
        # Add single data points (pair) (before computing mean on classes)
        marker_single     = '.'
        markersize_single = 1

        cmap = plt.get_cmap('viridis')

        label_single = 'full data point (pair)'
        for i in range(nclasses):
            plt.plot(x_full[class_id_full==i], y_full[class_id_full==i], alpha=.3, ls='', marker=marker_single, markersize=markersize_single, color=cmap(i/(nclasses-1)), label=label_single)
            label_single = None
    
    plt.plot(x_all, y_all, ls='', marker=marker_data_all , markersize=markersize_data_all , color=color_data_all , label='data')
    if len(x) > 0:
        plt.plot(x    , y    , ls='', marker=marker_data_used, markersize=markersize_data_used, color=color_data_used, label='data used for fitting')
    if plot_fit:
        plt.plot(xx_all, yy_all, ls=ls_fit_data_all , lw=lw_fit_data_all , color=color_fit_data_all)
        plt.plot(xx    , yy    , ls=ls_fit_data_used, lw=lw_fit_data_used, color=color_fit_data_used, label='fit')
    
    # Add number of points in each class (text)
    for xi, yi, ni in zip(x_all, y_all, nb_points_per_class):
        if not np.isnan(xi) and not np.isnan(yi):
            plt.text(xi, yi, f'{ni}', ha='left', va='bottom')
    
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

# ----------------------------------------------------------------------------
def invert_Req(
        G,
        Req_target_dict,
        T_estimate_attr='T_estimate',
        T_estimate_start_dict=None,
        k=None,
        nit_max=100,
        tol=1.e-10,
        tol_step=1.e-10,
        T_clip_min=1.e-20,
        rescale_T=True,
        Req_err_type='SSE',
        return_Req_estimate_dict=True,
        return_Req_err=True,
        return_nit=False,
        return_Req_estimate_arr_list=False,
        return_Req_err_list=False,
        return_T_estimate_arr_list=False,
        verbose=0):
    """
    Inverts edges equivalent resistances.

    This function inverts equivalent resistances (:math:`R_{eq}`) given on every edge 
    of a connected graph by a Gauss-Newton optimisation scheme, i.e. it estimates the 
    conductances (`T`) on each edge such that the resulting edge equivalent 
    resistances are (as close as possible to) the target ones.

    This function uses the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.
    Note that edge weights for (the Laplacian matrix) is set to `T` estimates, 
    which change at each iteration.

    This function operates inplace on the graph `G`: the edge attribute
    `T_estimate_attr` contains the (final) edge conductance estimates.
    
    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    Req_target_dict : dict
        dictionary of target equivalent resistances (Req) on edges, where 
        the keys are the edges of `G` and the values are the target Req
    
    T_estimate_attr : str, default: 'T_estimate'
        name of the edge attribute used to store the (final) edge conductance estimates

    T_estimates_start_dict : dict, optional
        dictionary of starting edge conductance estimates, where 
        the keys are the edges of `G` and the values are the conductances;
        by default (`None`): starting conductance for edge uv, `T(uv)`, is set proportional
        to `1.0 / 0.5*(G.degree[u] + G.degree[v]) * Req_target_dict[(u, v)])` with
        the sum of `T(uv)*Req_target_dict[(u, v)]` over all edges `uv` is equal to the 
        number of graph nodes minus 1 (according to leverage scores property)

    k : int, optional
        number (max) of eigen values and eigen vectors (of the Laplacian
        matrix) to compute, the first `k` eigen values in ascending order 
        are considered;
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`
        
    nit_max : int, default: 100
        maximum number of iteration(s) (in Gauss-Newton algorithm), or maximum
        number of updates of the edge conductance estimates

    tol : float, default: 1.e-10
        positive float number, the tolerance for the error between target Req and 
        Req estimates, stop criterion for the Gauss-Newton algorithm
    
    tol_sep : float, default: 1.e-10
        positive float number, the tolerance for the relative absolute difference
        between two successive errors (between target Req and Req estimates), 
        stop criterion for the Gauss-Newton algorithm
    
    T_clip_min : float, default: 1.e-20
        the new estimate of `T` are clipped with min value `T_clip_min` at each 
        iteration of the Gauss-Newton algorithm (useful to avoid negative value)
    
    rescale_T : bool, default: True
        if `True`, the new estimate of `T` (after clipping) is rescaled such that
        the sum of `T(uv)*Req_target_dict[(u, v)]` over all edges `uv` is equal to the 
        number of graph nodes minus 1 (according to leverage scores property)

    Req_err_type : str {'MaxAE'|'MAE'|'MSE'|'RMSE'|'SAE'|'SSE'}, default:'SSE'
        type of error computed (between target Req and Req estimates):

        - 'MaxAE' : Maximum Absolute Error
        - 'MAE' : Mean Absolute Error
        - 'MSE' : Mean Square Error
        - 'RMSE' : Root Mean Square Error
        - 'SAE' : Sum of Absolute Error
        - 'SSE' : Sum of Square Error
    
    return_Req_estimate_dict : bool, default: True
        if `True`, the (final) edge equivalent resistance estimates corresponding to 
        the (final) edge conductance estimates are returned

    return_Req_err : bool, default: True
        if `True`, the error between the (final) edge equivalent resistances and
        the target ones is returned

    return_nit : bool, default: False
        if `True`, the number of iteration(s) done (in Gaussian-Newton algorithm) 
        is returned

    return_Req_estimate_arr_list : bool, default: False
        if `True`, the list of arrays of edge equivalent resistance estimates, 
        at each iteration, is returned

    return_Req_err_list : bool, default: False
        if `True`, the list of errors between the edge equivalent resistance estimates and
        the target ones, at each iteration, is returned

    return_T_estimate_arr_list : bool, default: False
        if `True`, the list of arrays of edge conductance estimates, at each iteration, 
        is returned

    Returns
    -------
    Req_estimate_dict : dict, optional
        if `return_Req_estimate_dict=True`, the dictionary of the (final) edge equivalent 
        resistances (corresponding to the (final) edge conductance estimates (see parameter 
        `T_estimate_attr`)): the keys are the edges, and the values are the (final) 
        equivalent resistance estimates

    Req_err : float, optional
        if `return_Req_err=True`, the error between the (final) edge equivalent resistance
        estimates and the target ones (type of error given by `Req_err_type`)
    
    nit : int
        if `return_nit=True`, the number of iteration(s) done (in Gaussian-Newton algorithm),
        or the number of updates of the edge conductance estimates

    Req_estimate_arr_list : list of 1D-arrays of shape (n_edges, )
        if `return_Req_estimate_arr_list=True`, the list of arrays of edge 
        equivalent resistance estimates, at each iteration: `Req_estimate_arr_list[i][j]` 
        is the value at the `i`-th iteration for the `j`-th edge; list of length `nit + 1`

    Req_err_list : list of floats
        if `return_Req_err_list=True`, the list of errors between the edge equivalent 
        resistance estimates and the target ones, at each iteration: `Req_err_list[i]`
        is the value for the `i`-th iteration; list of length `nit + 1`

    T_estimate_arr_list : list of 1D-arrays of shape (n_edges, )
        if `return_T_estimate_arr_list=True`, the list of arrays of edge
        conductance estimates, at each iteration: `T_estimate_arr_list[i][j]` is the
        value at the `i`-th iteration for the `j`-th edge; list of length `nit + 1`

    Notes
    -----
    - the iteration `i=0` corresponds to initial (starting) values \
    (see parameter `T_estimates_start_dict`)
    - the edge `j` refers to the `j`-th edge returned by `G.edges()` (index starting from 0)
    - `n_edges = G.number_of_edges()` is the number of edges in the graph `G`
    """
    if Req_err_type not in ('MaxAE', 'MAE', 'MSE', 'RMSE', 'SAE', 'SSE'):
        raise ValueError("`Req_err_type` not valid should be 'MaxAE', 'MAE', 'MSE', 'RMSE', 'SAE' or 'SSE'")

    # Set dictionary to convert node label to node index
    node_label2index = {u:i for i, u in enumerate(G.nodes())} 
    # node_label2index = kn.utils.get_node_label2index_dict(G) # equiv.

    # Get number of nodes and number of edges
    n_nodes = G.number_of_nodes()
    n_edges = G.number_of_edges()

    # Initialize lists to be returned (if needed)
    if return_Req_estimate_arr_list:
        Req_estimate_arr_list = []
    if return_Req_err_list:
        Req_err_list = []
    if return_T_estimate_arr_list:
        T_estimate_arr_list = []

    # Set array of Req_target
    Req_target_arr = np.asarray([Req_target_dict[(u, v)] for u, v in G.edges()])
    
    # Set array and dictionary of T_estimate (start)
    if T_estimate_start_dict is not None:
        T_estimate_arr = np.asarray([T_estimate_start_dict[(u, v)] for u, v in G.edges()])
        T_estimate_dict = T_estimate_start_dict
    else:
        # Default values
        T_estimate_arr = 1.0 / np.asarray([0.5*(G.degree[u] + G.degree[v]) for u, v in G.edges()])
        T_estimate_arr = (n_nodes - 1) / T_estimate_arr.sum() * T_estimate_arr * 1.0 / Req_target_arr
        T_estimate_dict = {e: v for e, v in zip(G.edges(), T_estimate_arr)}
    
    # Set T_estimates as graph edge attribute `T_estimate_attr`
    nx.set_edge_attributes(G, T_estimate_dict, T_estimate_attr)
    
    if return_T_estimate_arr_list:
        T_estimate_arr_list.append(T_estimate_arr)

    for nit in range(nit_max+1):
        # if verbose > 0:
        #     print(f'Iteration {nit:3d} ...')

        # Compute (first) eigen values and eigen vectors of the Laplacian matrix
        # (using the current T_estimate) 
        if verbose > 1:
            if k is None:
                print(f'Iteration {nit:3d} : compute all eigen values and eigen vectors of the Laplacian matrix ...')
            else:
                print(f'Iteration {nit:3d} : compute the first {k} (at max.) eigen values and eigen vectors of the Laplacian matrix ...')
        
        eigval, eigvec = kn.tools.laplacian_eigs(G, edge_weight=T_estimate_attr, k=k)

        # Compute Req_estimate and its Jacobian matrix
        if verbose > 1:
            print(f'Iteration {nit:3d} : compute Req estimate and its Jacobian matrix ... ')
        
        Req_estimate_arr = np.zeros(n_edges)
        J_Req_estimate_arr = np.zeros((n_edges, n_edges))
        for i, e in enumerate(G.edges()):
            if verbose > 2:
                print(f'Iteration {nit:3d} : compute Req estimate and its Jacobian matrix: edge {i+1:3d} of {n_edges:3d}')
            
            i0, i1 = node_label2index[e[0]], node_label2index[e[1]]
            p = eigvec[:, 1:] @ (1.0/eigval[1:] * (eigvec[i0, 1:] - eigvec[i1, 1:]))

            Req_estimate_arr[i] = p[i0] - p[i1]
            J_Req_estimate_arr[i, :] = [- (p[node_label2index[f[0]]] - p[node_label2index[f[1]]])**2 for f in G.edges()]

        # # Alternative (equivalent)
        # # -----------
        # Req_estimate_arr = np.zeros(n_edges)
        # J_Req_estimate_arr = np.zeros((n_edges, n_edges))
        # for i, e in enumerate(G.edges()):
        #     if verbose > 2:
        #         print(f'Iteration {nit:3d} : compute Req estimate and its Jacobian matrix: edge {i+1:3d} of {n_edges:3d}')
            
        #     q = np.zeros(n_nodes)
        #     i0, i1 = node_label2index[e[0]], node_label2index[e[1]]
        #     q[i0] = 1.0
        #     q[i1] = -1.0
        #     p = (eigvec[:, 1:] * 1.0/eigval[1:]) @ eigvec[:, 1:].T @ q

        #     Req_estimate_arr[i] = p[i0] - p[i1]
        #     J_Req_estimate_arr[i, :] = [- (p[node_label2index[f[0]]] - p[node_label2index[f[1]]])**2 for f in G.edges()]

        # # Alternative (equivalent)
        # # -----------
        # Req_estimate_arr = np.zeros(n_edges)
        # J_Req_estimate_arr = np.zeros((n_edges, n_edges))
        # for i, e in enumerate(G.edges()):
        #     if verbose > 2:
        #         print(f'Iteration {nit:3d} : compute Req estimate and its Jacobian matrix: edge {i+1:3d} of {n_edges:3d}')
        #
        #     q_nodes_dict = {u: 0.0 for u in G.nodes()}
        #     q_nodes_dict[e[0]] = 1.0
        #     q_nodes_dict[e[1]] = -1.0
        #     p_nodes_dict = solve_flow_without_bc(G, q_nodes_dict=q_nodes_dict, eigval=eigval, eigvec=eigvec)

        #     Req_estimate_arr[i] = p_nodes_dict[e[0]] - p_nodes_dict[e[1]]
        #     J_Req_estimate_arr[i, :] = [- (p_nodes_dict[f[0]] - p_nodes_dict[f[1]])**2 for f in G.edges()]
        # # -----------

        # Compute error for Req
        Req_residual_arr = Req_estimate_arr - Req_target_arr
        if Req_err_type == 'MaxAE':
            Req_err = np.max(np.abs(Req_residual_arr))
        elif Req_err_type == 'SAE':
            Req_err = np.sum(np.abs(Req_residual_arr))
        elif Req_err_type == 'MAE':
            Req_err = np.mean(np.abs(Req_residual_arr))
        elif Req_err_type == 'SSE':
            Req_err = np.sum(Req_residual_arr**2)
        elif Req_err_type == 'MSE':
            Req_err = np.mean(Req_residual_arr**2)
        elif Req_err_type == 'RMSE':
            Req_err = np.sqrt(np.mean(Req_residual_arr**2))

        if return_Req_estimate_arr_list:
            Req_estimate_arr_list.append(Req_estimate_arr)

        if return_Req_err_list:
            Req_err_list.append(Req_err)

        if verbose > 0:
            print(f'Iteration {nit:3d} : Req error ({Req_err_type}) = {Req_err:4e}')

        # Check convergence
        if Req_err < tol:
            if verbose > 0:
                print(f'Iteration {nit:3d} : convergence OK (Req error less than {tol})')
            break

        if nit > 0 and np.abs(Req_err - Req_err_prev) < Req_err_prev*tol_step:
            if verbose > 0:
                print(f'Iteration {nit:3d} : convergence OK (rel. abs. diff. between two last Req err less than {tol_step})')
            break

        if nit < nit_max:
            # Compute delta_T for next estimate
            if verbose > 1:
                print(f'Iteration {nit:3d} : compute update (delta) for T estimate')
           
            delta_T_arr = np.linalg.solve(J_Req_estimate_arr.T @ J_Req_estimate_arr, - J_Req_estimate_arr.T @ Req_residual_arr)

            # Set next estimate for T
            T_estimate_arr = T_estimate_arr + delta_T_arr
            T_estimate_arr = np.clip(T_estimate_arr, a_min=T_clip_min, a_max=None)  # avoid T value <= 0
            if rescale_T: 
                T_estimate_arr = T_estimate_arr / np.sum(T_estimate_arr*Req_target_arr) * (n_nodes - 1) # rescale T

            # Set T_estimates as graph edge attribute `T_estimate_attr`
            T_estimate_dict = {e: v for e, v in zip(G.edges(), T_estimate_arr)}
            nx.set_edge_attributes(G, T_estimate_dict, T_estimate_attr)

            if return_T_estimate_arr_list:
                T_estimate_arr_list.append(T_estimate_arr)

            # Save Req err for next iteration
            Req_err_prev = Req_err

    out = []
    if return_Req_estimate_dict:
        Req_estimate_dict = {e: v for e, v in zip(G.edges(), Req_estimate_arr)}
        out.append(Req_estimate_dict)

    if return_Req_err:
        out.append(Req_err)

    if return_nit:
        out.append(nit)

    if return_Req_estimate_arr_list:
        out.append(Req_estimate_arr_list)

    if return_Req_err_list:
        out.append(Req_err_list)

    if return_T_estimate_arr_list:
        out.append(T_estimate_arr_list)

    if len(out) == 0:
        return None

    if len(out) == 1:
        out = out[0]
    else:
        out = tuple(out)
    
    return out
# ----------------------------------------------------------------------------
