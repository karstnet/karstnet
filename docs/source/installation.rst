Installation guide
==================

Karstnet is available on:
    
    - `PyPI <https://pypi.org/project/karstnet>`_ (The Python Package Index)
    - `Github <https://github.com/karstnet/karstnet>`_ (repository)

Installation from `PyPI <https://pypi.org/project/karstnet>`_
-------------------------------------------------------------

In a terminal (Python prompt), type::

    pip install karstnet

Or, equivalently: `python -m pip install karstnet`.


Installation from the `Github repository <https://github.com/karstnet/karstnet>`_
---------------------------------------------------------------------------------

In a terminal (Python prompt), change directory where to download Karstnet, and type::

    git clone https://github.com/karstnet/karstnet.git
    cd karstnet
    pip install .

.. tip::
    Use `pip install . --verbose` or `pip install . -v` for printing (more) messages during the installation.

Alternatively:

- Instead of `git clone ...`, you can download Karstnet from the `Github repository <https://github.com/karstnet/karstnet>`_: click on the green button "code" and choose "Download ZIP". 
- Then, unzip the archive on your computer.
- Finally, in a terminal (Python prompt), go into the unzipped directory, and type `pip install .`

.. tip::
    To check if the installation was done properly, from the source directory, and after instaling **karstnet**, run::
        
        pytest tests/test_karstnet.py


Python environment
------------------
The file  `karstnet_env.yml <https://github.com/karstnet/karstnet/blob/master/karstnet_env.yml>`_ provided in the `Github repository <https://github.com/karstnet/karstnet>`_ can be used to create a new environment named `karstnet` (modify the first line in the file to change the environment name) with all dependencies including those for running Jupyter notebooks ; e.g. using `conda`, type in a terminal (Python prompt)::

    conda env create -f karstnet_env.yml

Then, to activate the environment, type::

    conda activate karstnet

Dependencies
------------
The karstnet package requires the following python packages to function properly:
 * geopandas
 * matplotlib
 * mplstereonet
 * networkx
 * numpy
 * pandas
 * pyvista
 * scipy

To use karstnet in a Jupyter notebook, you also need to install the following packages:
 * ipykernel
 * ipympl
 * pyvista[jupyter]

Important note
--------------
To use multiprocessing properly (functions `karsntet.tools.krige_node_attribute_mp` and `karsntet.tools.sgs_node_attribute_mp`), use the method 'fork' (this should be set explicitly from python 3.14, because it's not the default); if needed, at the beginning of your script, add the following lines::
    
    import multiprocessing
    multiprocessing.set_start_method("fork", force=True)
