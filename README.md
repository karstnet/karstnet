<!-- V2.0.0 TODOLIST

test Notebooks:
- [x] notebooks\Read_and_clean_therionSQL.ipynb 
	- [ ] mettre à jour import data pour seefehole
- [x] notebooks\Read_and_write_shapefile.ipynb
	- [ ] mettre à jour import data pour seefehole
- [ ] notebooks\Read_and_write_yamlfile_graph.ipynb
	- [ ] mettre à jour import data pour seefehole
- [ ] notebooks\Read_therionSQL_simple_example.ipynb
	- [ ] mettre à jour import data pour seefehole

add for all an intro part that says this notebook does this ... list
- [ ] notebooks\Read_and_clean_therionSQL.ipynb 
- [ ] notebooks\Read_and_write_shapefile.ipynb
- [ ] notebooks\Read_and_write_yamlfile_graph.ipynb
- [ ] notebooks\Read_therionSQL_simple_example.ipynb

Functions:
- [ ] src\karstnet\_io_func\yamlfile.py
- [ ] src\karstnet\_geom\geom.py
- [ ] src\karstnet\_io_func\aven.py
- [ ] src\karstnet\_io_func\compass.py
- [ ] src\karstnet\_io_func\export.csv
- [ ] src\karstnet\_io_func\gocad.py
- [ ] src\karstnet\_io_func\jason.py
- [x] src\karstnet\_io_func\kndata_csvfile.py
- [ ] src\karstnet\_io_func\pline.py
- [x] src\karstnet\_io_func\shapefile.py (updated docstring)
- [ ] src\karstnet\_io_func\text_files.py
- [ ] src\karstnet\_io_func\therion.py
- [x] src\karstnet\_io_func\yamlfile.py (commented and everything)
- [ ] src\karstnet\_misc\gen_network.py
- [ ] src\karstnet\_view\plot_fc_celia_toclean.py
- [ ] src\karstnet\_view\plot.py
- [ ] src\karstnet\tools.py
- [ ] src\karstnet\utils.py
- [ ] src\karstnet\_version.py

Update:
- [ ] readme
- [ ] changelog
- [ ] documentation

update READ THE DOC:
- [ ] api.rst
- [ ] conf.py
- [ ] data.rst
	- [ ] celia updated the datasets info
 	- [ ] verify info 
- [ ] example1
- [ ] example2
- [ ] index.rst
- [ ] installation.rst

Environment:
- [ ] dev should replace the previous environnement?
- [ ] verify if all the packages are needed
- [ ] is geone needed? do we want to keep krigeage?
- [ ] geopandas is only used for shapefile import/export function -->

# Karstnet - statistics of karstic networks


[![Documentation Status](https://readthedocs.org/projects/karstnet/badge/?version=latest)](https://karstnet.readthedocs.io/en/latest/?badge=latest)

**Current version : 2.0.2 - December 2026** <!-- Update manually here! see src/karstnet/_version.py -->

Karstnet is a python3 project providing tools for the statistical analysis of karstic networks.

Please check the file [changelog.md](https://github.com/karstnet/karstnet/blob/master/changelog.md) to track the novel functionalities of karstnet.

## Installation from [PyPI](https://pypi.org/project/karstnet)

In a terminal (Python prompt), type:

`pip install karstnet`

## Installation from Github

In a terminal (Python prompt), change directory where to download Karstnet, and type:

    git clone https://github.com/karstnet/karstnet.git
    cd karstnet
    pip install .

**Note.** Use `pip install . --verbose` or `pip install . -v` for printing (more) messages during the installation.

Alternatively:

- Instead of `git clone ...`, you can download Karstnet by clicking on the green button "code" and choose "Download ZIP". 
- Then, unzip the archive on your computer.
- Finally, in a terminal (Python prompt), go into the unzipped directory, and type `pip install .`

### Installation in editable mode

If you want to run it directly from the source files (useful for development), instead of `pip install .`, type:

`pip install -e .`

To install all the dependencies used in karstnet to have complete development environment:

`pip install -e .[dev]`

### Testing

If you start modifying the code, you should regularly check that you did not break some key features. For that you can run the unit tests.  From source directory, and after instaling **karstnet** run:

`pytest tests/test_karstnet.py`

**Note.** In a "Python session", to import and print version of the Karstnet package, type:

```
import karstnet as kn
print(kn.__version__)
```

### Python environment

The file  `karstnet_env.yml` can be used to create a new environment named `karstnet` (modify the first line in the file to change the environment name) with all dependencies including those for running Jupyter notebooks ; e.g. using `conda`, type in a terminal (Python prompt):

```
conda env create -f karstnet_env.yml
```
Then, to activate the environment, type::

```
conda activate karstnet
```


### Dependencies
The karstnet package requires the following python packages to function properly:

- geopandas
- matplotlib
- mplstereonet
- networkx
- numpy
- pandas
- pyvista
- scipy

To use karstnet in a Jupyter notebook, you also need to install the following packages:

- ipykernel
- ipympl
- pyvista[jupyter]

### Important note

To use multiprocessing properly (functions `karsntet.tools.krige_node_attribute_mp` and `karsntet.tools.sgs_node_attribute_mp`), use the method 'fork' (this should be set explicitly from python 3.14, because it's not the default); if needed, at the beginning of your script, add the following lines:

```    
import multiprocessing
multiprocessing.set_start_method("fork", force=True)
```

## Documentation and examples

The documentation of Karstnet is on https://karstnet.readthedocs.io.

The notebooks (examples) from the documentation are available in [docs/source/notebooks](https://github.com/karstnet/karstnet/blob/master/docs/source/notebooks).

### Additional resources

A french version of a guide for students willing to code karstnet extensions is available:
[FR_GuideDebutant_karstnet_jupyter_github.pdf](https://github.com/karstnet/karstnet/blob/master/docs/pdf/FR_GuideDebutant_karstnet_jupyter_github.pdf)

**Remark on ENTROPIES**

Note that, by default, Karstnet computes Entropies as described in the paper (mode = "default") : 
on normalized values ranged on 10 bins for branch lengths and on 18 bins of 10° for orientations

**If you want to compute entropies using Sturges'rule use**

l_entrop = myKGraph.length_entropy(mode = "sturges")
or_entropy = myKGraph.orientation_entropy(mode = "sturges")


## Reference and Corrigendum

The karstnet package implements some of the statistical metrics that were investigated and discussed in:
- Collon, P., Bernasconi D., Vuilleumier C., and Renard P., 2017, Statistical metrics for the characterization of karst network geometry and topology. Geomorphology. 283: 122-142 [doi:10.1016/j.geomorph.2017.01.034]
(http://dx.doi.org/doi:10.1016/j.geomorph.2017.01.034)

An **updated paper** (see remarks below) is available in the "doc" folder of this github repository, [2016Pap_Collon_Geomorphology_Autho_Upd_2021.pdf](https://github.com/karstnet/karstnet/blob/master/docs/pdf/2016Pap_Collon_Geomorphology_Autho_Upd_2021.pdf), and 
can be downloaded here  <https://hal.univ-lorraine.fr/hal-01468055v3/document> (complete link : <https://hal.univ-lorraine.fr/hal-01468055>).

**Concerning the paper, important remarks should be made :** 

There was some **errors** in the old Matlab implementation (the one used for the paper) **that have been corrected in Karstnet**. A **corrigendum** has been published in Geomorphology journal : Geomorphology 389, 107848. [doi:10.1016/j.geomorph.2021.107848](http://dx.doi.org/doi:10.1016/j.geomorph.2021.107848). The **results** obtained on the same 34 networks than the ones used for the paper but with the **implementation of Karstnet** are proposed for information in [New_Statistics_results.xls](https://github.com/karstnet/karstnet/blob/master/docs/data_table/NewStatistics_result.xlsx) as well as the updated author version of the paper in pdf: [2016Pap_Collon_Geomorphology_Autho_Upd_2021.pdf](https://github.com/karstnet/karstnet/blob/master/docs/pdf/2016Pap_Collon_Geomorphology_Autho_Upd_2021.pdf).

Here we summarize the main differences : 

**Correlation of Vertex Degrees, rk** : The corrected values of the correlation of vertex degree, rk, are all negative, indicating that the karstic networks in our data set are disassortative as it was reported for other natural networks by Newman (2002). 
	
**Branch lengths entropy, Hlen** : In the previous Matlab code, we computed the branch length entropy on 11 bins instead of the 10 bins described in the paper. Correcting this (computing on 10 bins) slightly decreases the values, ranging now from 0.07 to 0.67 instead of 0.18 to 0.74 (page 9). The Karstnet values are now correct. 

**CVlengths** : just an error of transcription in the table 2 of the paper where CVlen was supposed to be provided in %, but was provided in standard number

**branch lengths** : In the previous code, when computing the mean length of the branches, the looping branches (branches that closes on the starting point) were ignored. If this is meaningful for tortuosity computation, these branches should not be ignored for the mean length computation. This has been corrected and explains the minor differences observable for the mean length values of Agen Allwed, Daren Cilau, Foussoubie Goule, Krubera, Lechuguilla, MammuthHöhle, Ratasse, SaintMarcel, Sakany, Shuanghe, SiebenHengsteFull and SiebenHengsteSP2.
	
**SPL** : In addition, the previous code also ignored independent connected components of two nodes. This is not justified. This correction slightly impacts the values of the (SPL) coefficient of Agen Allwed, Arphidia Robinet, Daren Cilau, Grotte du Roy, Krubera, Lechuguilla, Llangattwg, MammuthHöhle Ratasse, SaintMarcel, Sakany, SiebenHengsteUpPart

We are sorry for any inconvenience.

## Authors
Karstnet is developped by the Karstnet team:

   - [Philippe Renard](https://www.unine.ch/chyn/biography/philippe-renard)
   - [Pauline Collon](http://www.ring-team.org/index.php/home/team?view=user&limitstart=0&id=189)
   - [Celia Trunz](https://scholar.google.com/citations?user=fiCgGZIAAAAJ)
   - [Julien Straubhaar](https://scholar.google.com/citations?user=N52N2P0AAAAJ)

## License

Released under the [MIT license](https://github.com/karstnet/karstnet/blob/master/LICENSE).
