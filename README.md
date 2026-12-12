# hazard2csep

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.23812075.svg)](https://doi.org/10.5281/zenodo.23812075)

Interface tool between [pyCSEP](https://github.com/SCECcode/pycsep) and [OpenQuake](https://github.com/gem/oq-engine) hazard models.


## Overview

This application tool reads the files of Source Model used in Seismic Hazard Analysis, in the OpenQuake format, and creates (pseudo)equivalent CSEP forecasts for testing purposes. The tool is based on the [pyCSEP](https://github.com/SCECcode/pycsep) and [OpenQuake](https://github.com/gem/oq-engine) libraries. 

The tool has the following main functionalities:

* Read, create and merge the spatial-magnitude region of the source model components (multiple).
* Intersect regions of different source models, so testing can be performed on a common region.
* Project the source model rates to the CSEP-style spatial-magnitude grid.

## Installation

```shell
conda env create -f environment.yml
conda activate hazard2csep
pip install --no-deps -e .
```

Dependencies are pinned to the tested versions (`openquake.engine` 3.19, `pycsep` 0.8.2+, python < 3.13).
Installing `openquake.engine` with pip alone does not pin its own dependencies; use conda-forge, or
GEM's requirement files for your python version and platform (see the oq-engine repository).

## Projection rules

The forecast is the expected number of OpenQuake rupture hypocentres per cell and magnitude bin:

* Magnitudes: each MFD bin goes to the CSEP bin that contains its centre, which is the magnitude
  OpenQuake gives to its ruptures. The last CSEP bin is open, as in pyCSEP.
* Depth (`max_depth`): point, multi-point and area sources keep the share of their hypocentral
  depth distribution at or above `max_depth`. Faults keep the share of their surface above it.
* Space: points go to the cell containing them (or are spread over `--point-cell`). Area sources
  and fault surface projections are shared by equal area; vertical faults by trace length.
* Region: when not given, it is made of the cells that receive rate.

## Get Regions

Gets the closed (convex hull) region of the source model, intersected to a CSEP-style grid

```shell
cd examples/a_eshm13_faultareasources
hazard2csep region --plot fs_bg_source_model.xml
```

## Get Forecast

Projects the source model rates to a CSEP-style grid

```shell
cd examples/a_eshm13_faultareasources
hazard2csep project --plot fs_bg_source_model.xml
```

or alternatively, project the model onto a predetermined region:

```shell
cd examples/a_eshm13_faultareasources
hazard2csep project --plot -r region.txt fs_bg_source_model.xml
```



## Download related data

Download ESHM20 (Danciu et al., 2021)

```shell
git clone https://gitlab.seismo.ethz.ch/efehr/eshm20 --depth=1
```

Download ESHM13 (Woessner et al., 2015)
```shell
wget http://hazard.efehr.org/export/sites/efehr/.galleries/dwl_europe2013/SHARE_OQ_input_20140807.zip_2063069299.zip -O temp.zip && unzip temp.zip -d eshm13 && rm temp.zip 
unzip eshm13/SHARE_OQ_input_20140807/source_models.zip -d eshm13/SHARE_OQ_input_20140807/

```


## Citation

If you use hazard2csep, please cite it with the metadata in [CITATION.cff](CITATION.cff) (GitHub's "Cite this repository" button), or as:

Iturrieta, P., Savran, W. H., Khawaja, A. M., Bayona, J. A., Schorlemmer, D., Silva, F., Maechling, P. J., & Werner, M. J. hazard2csep: From seismic hazard models to testable earthquake forecasts. Zenodo. https://doi.org/10.5281/zenodo.23812075

The DOI above always resolves to the latest version; each release has its own version DOI on Zenodo.

## Acknowledgements

hazard2csep was developed within the EU project Geo-INQUIRE (Grant Agreement No. 101058518).

## References and Links

* pyCSEP: https://github.com/SCECcode/pycsep


Savran, W. H., Bayona, J. A., Iturrieta, P., Asim, K. M., Bao, H., Bayliss, K., Herrmann, M., Schorlemmer, D., Maechling, P. J. & Werner, M. J. (2022). pyCSEP: A python toolkit for earthquake forecast developers. Seismological Research Letters, 93(5), 2858-2870. https://doi.org/10.1785/0220220033

* OpenQuake: https://github.com/gem/oq-engine

Pagani, M., Monelli, D., Weatherill, G., Danciu, L., Crowley, H., Silva, V., ... & Vigano, D. (2014). OpenQuake engine: An open hazard (and risk) software for the global earthquake model. Seismological Research Letters, 85(3), 692-702.


* The 2013 European Seismic Hazard Model

Woessner, J., Danciu L., D. Giardini and the SHARE consortium (2015), The 2013 European Seismic Hazard Model: key components and results, Bull. Earthq. Eng., doi:10.1007/s10518-015-9795-1.

* The 2020 European Seismic Hazard Model:

Danciu L., Nandan S., Reyes C., Basili R., Weatherill G., Beauval C., Rovida A., Vilanova S., Sesetyan K., Bard P-Y., Cotton F., Wiemer S., Giardini D. (2021) - The 2020 update of the European Seismic Hazard Model: Model Overview. EFEHR Technical Report 001, v1.0.0, https://doi.org/10.12686/a15

