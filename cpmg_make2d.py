"""
A script for splitting a zero-separated echo train into a series of individual
echoes. The split echoes are saved in a ser file in a new 2D dataset, accompanied 
by a proper vdlist. Therefore, the echoes can be treated with Topspin's T1T2 toolbox 
as regular pseudo-2D relaxation data.

Suitable for 1D qcpmg and similar pulse programs with continuous sampling, provided 
that individual echoes are separated by at least one zero (for ease of splitting). 
A pulse program op_qcpmg delivered with xpy3-tools can return such a zero-separated 
echo train for you. The script employs the Bruker AU progam make2d, so make sure that 
make2d is compiled (for compiling how-tos see TopSpin AU Programming manual). 

Usage requires Python 3.8+ environment

 - from shell (terminal):     python3 <script-name>
 - from TopSpin command line: xpy3 <script-name> 

written by Oleg Petrov (oleg.petrov@matfyz.cuni.cz)
version of February 22, 2026 
 
"""
import brukerIO
import numpy as np
import sys

from bruker.api.topspin import Topspin
from bruker.data.nmr import *
from pathlib import Path
from pybaselines.classification import _find_peak_segments
from statistics import mode
from utils import NMRDataSetAttributes
          

# create TopSpin interface object
ts = Topspin()
dp = ts.getDataProvider()

# initialize a NMRDataSet object with the current 1D dataset
proton = dp.getCurrentDataset()
if not proton or proton.getDimension() > 1: 
    ts.showError("Please switch to a 1D data set ")
    sys.exit(0)

# initialize a brukerIO.dataset object with the current 1D dataset
a = NMRDataSetAttributes(proton)
dta = brukerIO.dataset([a.name, a.expno, a.procno, a.dir])

# read the echo train
y = dta.readfidc(rmGRPDLY=False, applyNC=False)
x = dta.getxtime()[::2]

# split the echo train into individual echoes
starts, ends = _find_peak_segments(y == 0)
period  = mode(ends - starts)

if len(starts) == 1:
    ts.showError("Cannot find zero-separated segments in the signal:\nMake sure program runs on proper data set.")
    sys.exit(0)

# deal with missing echoes, if any:    
idx = (np.diff(starts) > 1.5 * period).nonzero()[0] + 1
starts = np.insert(starts, idx, starts[idx-1] + period)

y2 = [y[i:j+1] for i,j in zip(starts, starts + period)]
x2 = [x[i:j+1] for i,j in zip(starts, starts + period)]  
if len(y2[-1]) != len(y2[0]):
    y2 = y2[:-1]
    x2 = x2[:-1]
    
y2 = np.asarray(y2)
x2 = np.asarray(x2)
       
# make a 2D dataset out of the current 1D dataset
proton.launch("xauw make2d")

# initialize NMRDataSet and brukerIO.dataset objects with the new 2D dataset
hsqc = dp.getCurrentDataset()
a = NMRDataSetAttributes(hsqc)
dta = brukerIO.dataset([a.name, a.expno, a.procno, a.dir])

# create an empty ser file
path = Path(dta.returnacqpath() + "ser")
path.touch()

# write y2 to the ser file
ser_size = list(y2.shape)
ser_size[1] = ser_size[1] * 2 
ser_array = np.empty(ser_size, dtype="float64")

ser_array[:,::2] = y2.real
ser_array[:,1::2] = y2.imag
dta.writeser(ser_array)

# make vdlist
path = Path(dta.returnacqpath() + "vdlist")
np.savetxt(path, np.mean(x2, axis=1), fmt='%.4f', header='echo time (s)', newline='\r\n') 

# set up relevant parameters
hsqc.setPar("1 BF1", proton.getPar("BF1"))
hsqc.setPar("1 SFO1", proton.getPar("SFO1"))
hsqc.setPar("1 O1", proton.getPar("O1"))

hsqc.setPar("1 TD", y2.shape[0])
hsqc.setPar("1 FnMODE", "1")
hsqc.setPar("1 SI", y2.shape[0]*2)
SI = int(hsqc.getPar("1 SI"))
if (SI/2 > y2.shape[0]):
    hsqc.setPar("1 SI", SI/2)

hsqc.setPar("TD", y2.shape[1]*2)
hsqc.setPar("TDoff", 0)    
hsqc.setPar("ABSF1", 1000.0)
hsqc.setPar("ABSF2", -1000.0)
hsqc.setPar("PH_mod", "1")
hsqc.setPar("SI", y2.shape[1]*2)
