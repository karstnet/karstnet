"""
Module `_tools.laplacian`
-------------------------

The module `_tools.laplacian` is accessible as `tools`. It contains functions
related to the Laplacian matrix of a graph.
"""

import numpy as np
import networkx as nx
import scipy


# ============================================================================
# Tools for graph related to laplacian
# ============================================================================

# ----------------------------------------------------------------------------
def laplacian_eigs(
        G, 
        edge_weight=None, 
        k=None,
        normalized_laplacian=False,
        **kwargs):
    """
    Computes the first eigen values and vectors of the Laplacian matrix.

    Let :math:`L` be the (weighted) Laplacian matrix of the graph, i.e.
    :math:`L = D - A` is a :math:`n \\times n` symmetric matrix, where 
    :math:`n` is the number of graph nodes, :math:`D` is the diagonal matrix 
    with :math:`D(i)` equal to the  degree of the i-th node (or the sum of the 
    weight of the edges with an extremity at the i-th node) and :math:`A` the 
    adjacency matrix with :math:`A(i,j)` equal -1 (or :math:`-w(e)`) if the an
    edge :math:`e` exists between the i-th and j-th nodes.

    For a connected graph (i.e. with one connected component), 
    :math:`\\operatorname{Ker}(L) = <(1, 1, ..., 1)^\\top>`, and the eigen values
    verify :math:`0 = \\lambda_1 < \\lambda_2 \\leq \\ldots \\lambda_n`.

    This function computes the first `k` eigen values and eigen vectors, 
    see parameter `k` below.

    Parameters
    ----------
    G : networkx.Graph
        graph

    k : int, optional
        number (max) of eigen values and eigen vectors to compute, 
        the first `k` eigen values in ascending order are considered;
        by default (`None`): all eigen values and eigen vectors are 
        computed, i.e. `k` is set to `G.number_of_nodes()`

    edge_weight : str, optional
        name of the edge attribute used as weight
        by default (`None`) : all edges have a weight of 1
    
    normalized_laplacian : bool, default: False
        if `True`, the first eigenvalues and eigenvectors of the 
        normalized Laplacian matrix, i.e. 
        :math:`D^{-1/2}\\cdot L \\cdot D^{-1/2}`, where :math:`D` is 
        the (weighted) degree diagonal matrix of the graph;
        note that the eigenvalues of the normalized Laplacian matrix
        are all in the interval [0, 2]

    kwargs : dict
        keyword arguments passed to the function 
        `scipy.sparse.linalg.eigsh` to compute the `k` first eigen values
        and eigen vectors (unused if `k >= G.number_of_nodes()`, in this 
        case, the function `scipy.linalg.eigh` is used); 
        note: the parameter `which`, if not given in `kwargs`, is set to 
        'SM' (smallest eigen values are considered)

    Returns
    -------
    eigval : 1d-array of shape (k, )
        array of the first k eighen values of the Laplacian matrix, in 
        ascending order; 
        note: for a connected graph, 
        `0 = eigval[0] < eigenval[1] <= eigenval[2] ...`

    eigvec : 2d-array of shape (n, k)
        array of the first k eighen vectors (in columns) of the Laplacian matrix, 
        (n is the number of nodes in the graph), the eigen vectors are 
        normalized (norm of 1);
        note: for a connected graph, `eigvec[:,0]` is proportional to the 
        vector `[1, 1, ..., 1]`
    """
    if normalized_laplacian:
        # L: normalized Laplacian matrix (sparse matrix in CSR format)
        L = nx.normalized_laplacian_matrix(G, weight=edge_weight)
    else:
        # L: Laplacian matrix (sparse matrix in CSR format)
        L = nx.laplacian_matrix(G, weight=edge_weight)

    if k is None or k >= G.number_of_nodes():
        # Compute all eigen values and eigen vectors
        eigval, eigvec = np.linalg.eigh(L.toarray())
        
        # # Equivalent:
        # eigval, eigvec = scipy.linalg.eigh(L.toarray())

        # # Equivalent (slower, symmetry of L is not assumed), and the eigen values are not sorted
        # eigval, eigvec = np.linalg.eig(L.toarray())
        # # or :
        # eigval, eigvec = scipy.linalg.eig(L.toarray())
        # # Sort eigen values in ascending order and set eigen vectors accordingly
        # ind = np.argsort(eigval)
        # eigval = eigval[ind]
        # eigvec = eigvec[:, ind]
    else:
        if 'which' not in kwargs.keys():
            kwargs['which'] = 'SM' # smallest eigen values
        
        eigval, eigvec = scipy.sparse.linalg.eigsh(L.astype('float'), k=k, **kwargs)

    return eigval, eigvec
# ----------------------------------------------------------------------------

# ----------------------------------------------------------------------------
def laplacian_pseudo_inverse(
        G, 
        edge_weight=None, 
        k=None, 
        eigval=None, 
        eigvec=None, 
        **kwargs):
    """
    Computes the pseudo inverse of the Laplacian matrix, for a connected graph.

    Let :math:`L` be the (weighted) Laplacian matrix of the graph, i.e.
    :math:`L = D - A` is a :math:`n \\times n` symmetric matrix, where 
    :math:`n` is the number of graph nodes, :math:`D` is the diagonal matrix 
    with :math:`D(i)` equal to the  degree of the i-th node (or the sum of the 
    weight of the edges with an extremity at the i-th node) and :math:`A` the 
    adjacency matrix with :math:`A(i,j)` equal -1 (or :math:`-w(e)`) if the an
    edge :math:`e` exists between the i-th and j-th nodes.

    For a connected graph (i.e. with one connected component), 
    :math:`\\operatorname{Ker}(L) = <(1, 1, ..., 1)^\\top>`, and the eigen values
    verify :math:`0 = \\lambda_1 < \\lambda_2 \leq \\ldots \\lambda_n`.

    Let :math:`L^{+}` be the pseudo inverse of the Laplacian matrix, then
    
    .. math::
        L^{+}=\\sum_{i} \\frac{1}{\\lambda_i} u_i \\cdot u_i^\\top,
    
    where :math:`u_i` is a eigen vector of norm 1 for the eigen value
    :math:`\\lambda_i`, and where the sum goes through the non-zero eigen 
    values.

    Furthermore, 
    
    .. math::
        L^{+} \\cdot L = L \\cdot L^{+} = \\sum_{i} u_i \\cdot u_i^\\top,

    with the same sum indices as above, is the orthogonal projection onto 
    :math:`\\operatorname{Im}(L) = \operatorname{Ker}(L)^\\bot`.

    This function computes the approximation of the pseudo inverse of 
    the Laplacian matrix by accounting for the first `k` eigen values and 
    eigen vectors (of the Laplacian matrix), see parameter `k` below.

    Parameters
    ----------
    G : networkx.Graph
        graph, must be connected (i.e. with one connected component)

    edge_weight : str, optional
        name of the edge attribute used as weight; 
        unused if `eigval` and `eigvec` are specified (not `None`);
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
    Lpinv : 2d-array of shape (n, n)
        array of shape (n, n), (approximation of) pseudo inverse of the 
        Laplacian matrix (see above)
    """
    if eigvec is None or eigval is None:
        eigval, eigvec = laplacian_eigs(G, edge_weight=edge_weight, k=k, **kwargs)

    # Psendo inverse (approximation) of the Laplacian matrix
    Lpinv = (eigvec[:,1:] * 1.0/eigval[1:]) @ eigvec[:,1:].T
    # Lpinv = eigvec[:,1:] @ np.diag(1.0/eigval[1:]) @ eigvec[:,1:].T # equiv
    # Lpinv = np.sum([1/eigval[i] * np.outer(eigvec[:, i], eigvec[:, i]) for i in range(1, len(eigval))], axis=0) # equiv

    # # Projection onto (ker L)-orthogonal
    # G_proj = eigvec[:,1:] @ eigvec[:,1:].T
    # # G_proj = np.sum([np.outer(eigvec[:, i], eigvec[:, i]) for i in range(1, len(eigval))], axis=0) # equiv.
    # np.allclose(Lpinv @ L, G_proj) # should be True

    return Lpinv
# ----------------------------------------------------------------------------
