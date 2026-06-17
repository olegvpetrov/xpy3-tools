xpy3-tools is a collection of Python scripts for NMR data processing, designed to be suitable for use with Bruker's Topspin. As such, they rely on the Bruker Python API introduced in Topspin 4.1.3. The scripts primarily target the author's own practice, but might be of interest to other NMR practitioners. The present version (v1.8) of xpy3-tools comprises 19 scripts, which number is going to be extended in future. Full description and usage examples are given in doc/tutorial_v1.8.pdf. 

Since Topspin 4.2, Python 3 scripts can be run directly from Topspin's command line by typing xpy3 script_name. In this respect, xpy3-tools are similar to Jython scripts from Topspin's standard library. They can be also run as regular Python programs in terminal (console) or be launched from a dedicated IDE such as Spyder or VSCode, provided that a relevant NMR dataset is open in Topspin's window and the embedded web service (REST) is running. For detailed description of Topspin Python interface see 
https://www.bruker.com/en/products-and-solutions/mr/nmr-software/topspin/topspin-python-interface.html. 

## List of scripts: 
* baseline/baseline2 : baseline correction of a single spectrum or a series of spectra
* baseplane : baseline correction of a 2D spectrum, applied in both directions
* cpmg_fp : whole-echo processing for a CPMG type echo trains
* cpmg_make2d : split an echo train into individual echo segments and save them as a psudo-2D dataset
* cpmg_recursive : fit mono-exponential recursive model to T2-relaxation curves
* cpmg_relaxation : fit mono- and stretched-exponential models to T2-relaxation curves 
* denoise/denoise2 : noise removal in 1D/2D time-domain signals
* icoshift : peak alignment over a series of spectra
* lp : forward linear prediction of 1D time-domain signals
* lp2 : forward linear prediction of 2D spectra in indirect dimension
* phase_fid : zero-order phasing (rotation) of 1D time-domain signals
* rotsync/rotsync_plus : reconstruction of rotor-syncronized MAS spectra from arbitrarily sampled fid's
* sino_fid : signal-to-noise ratio calculator for 1D time-domain signals
* symmetrize : symmetrization of spinning sidebands in MAS spectra of quadrupolar nuclei with half-integer spins
* t1denoise : removal of t1-noise in 2D spectra
* t1t2 : basic relaxation analysis on a series of spectra in pseudo-2D datasets 
* utils : contains common utility functions and classes

## Installation
1) You can use pip to install required packages (dependencies) in Python 3 environment. Open a terminal/command prompt, cd to the folder containing a Python 3.x interpreter and run

python3.x pip3.x install -r path/to/requirements.txt path/to/ts_remote_api*.whl path/to/bruker_nmr_api*.whl

The file requirements.txt is from this repository and the Bruker API packages (the .whl files) can be found in [TOPSPIN]/python/examples or, in case of Topspin 4.1, downloaded from bruker.com. 

2) Topspin 4.1.4+ comes with a preinstalled Python 3 environment in [TOPSPIN]/python/lib/python3.x/ which includes the Bruker Python API.

3) A special care must be taken of the module BrukerIO. The package JTutils that contains this module cannot be installed via pip. So copy brukerIO.py directly from the JTutils homepage at https://github.com/jtrebosc/JTutils/blob/master/CpyLib/ and paste it in the destination folder for xpy3-tools (see next paragraph).

4) To be able to run xpy3-tools from the Topspin command line, place the whole package in [TOPSPIN]/python/examples. Should you prefer another location for the scripts, extend a Topspin search path for Python 3 modules accordingly, as described in Section 3.2 in [this_package]/doc/tutorial_v1.8.pdf.

## Citing
If you find xpy3-tools useful in your research please cite the package as:

https://github.com/olegvpetrov/xpy3-tools

## Contact
Please contact oleg.petrov@matfyz.cuni.cz with any quesitons, feedback, or suggestions.

## License
MIT



