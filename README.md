# tile_analysis

This project performs analysis of TileCal radiation damage per tile.
The damage is evaluated using Cs scan data.
The Cs scan is performed multiple times during LHC operation time,
each with a time stamp ```T_x```.
Cs scan runs a radioactive Cs source with a known strength through all tiles,
the response of the tiles are recorded by the detector.
The response (the measured intensitivy) is expected to degrade over time, representing the radiation damage.
Therefore for each tile, the intensity at ```T_x+1``` will be lower than ```T_x```.
The damage is quatified using the intensity ratio ```I(T_x+1)/I(T_x)```.

The intensities are quantified by Adria (see [slides](https://indico.cern.ch/event/1286739/contributions/5451395/attachments/2667179/4622271/Meeting%202023-06-15%20(TileCal%20week).pdf), all [results](https://cernbox.cern.ch/files/link/public/unymArf7XIBJU0G?tiles-size=1&items-per-page=100&view-mode=resource-table), and [code](https://gitlab.cern.ch/adberroc/individual-tile-fitting)).


The tiles at different positions of the detector received different level of radiation.
The level of damage is therefore different.
This analysis aims to do the following:
 - the damage vs. tile position in z, for each row of the tile;
 - comparison of the rows at different phi;
 - comparison of and ratio between the different rows.


## Getting started

Use ```setup.sh```, which contains the following:
```
setupATLAS
lsetup "root 6.34.04-x86_64-el9-gcc13-opt"
```
This corresponds to python version 3.11.9.


Input files are hardcoded in ```lib/utils.py``` with ```INPUT_PREFIX``` and ```DATES```.
All input files are produced by Adria using [this repo](https://gitlab.cern.ch/adberroc/individual-tile-fitting).

The ```main``` for now is ```tile.py```.

