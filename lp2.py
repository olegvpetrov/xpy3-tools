'''
Forward linear prediction in indirect dimension (2D).

This script works on the data stored in 2rr, 2ir, 2ri, 2ii files resulting from
sequentially applied Topspin commands xf2 and xtrfp1. The latter only is used to
invoke the embedded LP and thus to automatically modify all relevant parameters 
for a new data shape. Data extrapolation in lp2 is carried out for each data 
column individually, using combined parts of odd and even rows as complex pairs. 
It is a classical LP procedure which employs a recurrent forecast algorithm [1] 
for LP coefficients computation. The resulting points from the forecasting algorithm 
will replace those predicted by the embedded LP, with the display under the tab 
SPECTRUM updated accordingly for the user's approval. If it looks good, the user 
may proceed to FT in the indirect dimension with the command xf1.

WARNING: Currently applicable to data sets with acquisition mode (FnMODE) of States 
or States-TPPI only.

[1] N. Golyandina, A. Zhigljavsky (2013) Singular Spectrum Analysis for Time Series. 
    Springer, Heidelberg.
[2] P. Koehl, Prog. in NMR Spectrosc. 34 (1999) 257.

Usage requires Python 3.8+ environment

 - from shell (terminal):  python3 <script-name>
 - from TopSpin command line: xpy3 <script-name> 
 
written by Oleg Petrov (oleg.petrov@matfyz.cuni.cz)
version of June 17, 2026

Copyright 2026 Oleg Petrov 
SPDX-License-Identifier: MIT

'''
import argparse
import brukerIO
import numpy as np
import sys
import utils
import warnings

from bruker.api.topspin import Topspin
from bruker.data.nmr import *
from scipy.linalg import hankel
from time import sleep

try:
    warnings.filterwarnings(action="ignore", category=np.ComplexWarning)
except AttributeError:
    warnings.filterwarnings(action="ignore", category=np.exceptions.ComplexWarning)

complex_types = [np.complex64, np.complex128]
 
def recurrent_forecast(data, npred, ncoef=None, average_coef=False):
    """
    Recurrent forecasting algorithm from (Golyandina and Zhigljavsky 2013, p. 73).
        
    Parameters
    ----------
    data : either 1d or a series of 1d arrays concatenated along the second axis
        Input data points.
        
    npred : int
        Number of predicted points.
        
    ncoef : int
        Number of linear prediction coefficients, defaults to len(data)//3 - 1 
        
    average_coef: False
        If False, column-vectors are predicted using individual LP coefficients. 
        If True, colum-vectors are predicted using average LP coefficients.

    Returns
    ----------
    data_plus: ndarray
        Input data concatinated with predicted data, of total size len(data) + npred
        
    """     
    N = len(data)
    L = ncoef + 1 if ncoef else N//3
    K = N - L + 1
    
    data = np.reshape(data, (N, -1)) 
    M = data.shape[1] # <-- number of column-vectors subjected to extrapolation
    
    data_plus = np.r_[data, np.zeros( (npred, M) )]
    lpc = np.zeros((L - 1, M), dtype=data.dtype)

    npc = 0
    for i in range(M):
        X = hankel(data[:L,i], data[L-1:,i])
        pca = utils.PCA(X)
                
        # specify the number of significant PCs
        if npc == 0:
            npc = pca.gavish_donoho_indicator()
#            npc = pca.malinowski_indicator()
                        
        # compute LP coefficients for ith column of data 
        lpc[:,i] = _find_lpc(pca.U[:,:npc])
        
        # perform low-rank approximation of data
        data_plus[:N,i] = _hankel_vector(pca.approximate(npc))
    
    if average_coef and M > 1:    
        # replace each column in lpc with the mean column
        avg = np.mean(lpc, axis=1)
        lpc[:] = avg[:,np.newaxis]
    
    # extrapolate data along columns  
    for i in range(M):        
        for m in range(npred):   
            data_plus[N+m,i] =  lpc[:,i].conj() @ data_plus[K+m:-npred+m,i]

    data_plus[:N] = data
        
    if M > 1:
        return data_plus 
    else: 
        return data_plus.reshape(-1)
        
def _find_lpc(P):
    """
    Find linear prediction coefficients from provided PC vectors.
    """     
    nu_sq = P[-1] @ P[-1].T.conj()
    R = 1/(1 - nu_sq) * (P[-1].conj() @ P[:-1].T) # <-- LP coefficients
    
    # deal with numerical instabitily (for rationale see Eqs. 27-34 in [2])
    roots = np.roots(np.r_[(1. + 0.j), -R[::-1]])      
    roots_fix = np.where(np.abs(roots) > 1, 1 / np.conj(roots), roots)
#    roots_fix = np.where(np.abs(roots) > 1, roots / np.abs(roots), roots)

    bad_root_cnt = list(roots_fix != roots).count(True)        
    if bad_root_cnt:  
        # re-calculate LP coefficients
        R_fix = -np.polynomial.polynomial.polyfromroots(roots_fix)
       
        # approve recaclulation
        if list(np.abs(np.roots(R_fix[::-1])) > 1).count(True) < bad_root_cnt:
            R = R_fix[:-1] # <-- fixed LP coefficients   
                
    return R    
        
def _toeplitz_vector(mat):
    """
    Convert Toeplitz matrix to 1D data. Credit to G. Laurent & P.-A. Gilles
    (denoise_nmr.py)
    """
    row, col = mat.shape
    points = row + col - 1
    data = np.zeros(points, dtype=mat.dtype)
    
    for i in range (0, points):
        data[i] = np.mean(np.diag(mat[:,:], i-row+1))        
    return data 

def _hankel_vector(mat):
    return _toeplitz_vector(mat[::-1])
   
# create TopSpin interface object
top = Topspin()
dp = top.getDataProvider()

# initialize it with current dataset
hsqc = dp.getCurrentDataset()
if not hsqc or hsqc.getDimension() != 2: 
    top.showError("This application requires a 2D data set.")
    sys.exit(0)

MC2 = hsqc.getPar('1s MC2')
if MC2 != '3' and MC2 != '4':
    top.showError("Requires aquisition mode (FnMODE) of States or States-TPPI.")
    sys.exit(0)
    
# initialize BrukerIO object with current dataset    
a = utils.NMRDataSetAttributes(hsqc)
dta = brukerIO.dataset([a.name, a.expno, a.procno, a.dir])

# make sure the number of acquired rows be even: discard unpaired row if any
TD = int(hsqc.getPar('1s TD'))
TD = 2 * int(TD // 2)

# check if shearing has been requested 
parser = argparse.ArgumentParser()
parser.add_argument("--xfshear", action="store_true")
args = parser.parse_args()

if args.xfshear: # execute xfshear prior to FT (F2)
    PH_mod = hsqc.getPar('2 PH_mod')
    BC_mod = hsqc.getPar('2 BC_mod')
    hsqc.launch('xauw op_xfshear')
    if dta.readprocpar('TI') == 'shearing done':
        hsqc.launch('xf2 proc')
    else:    
        sys.exit(0)
else:
    hsqc.setPar('1 XDIM', int(hsqc.getPar('1 SI')))
    hsqc.setPar('2 XDIM', int(hsqc.getPar('2 SI')))
    hsqc.launch('xf2 xdim') 
    sleep(0.1)

# fix parameters for the embedded LP
ME_mod = hsqc.getPar('1 ME_mod')
if ME_mod != '2':
    hsqc.setPar('1 ME_mod', '2')

NCOEF = int(hsqc.getPar('1 NCOEF'))
if NCOEF == 0 or NCOEF >= TD//4:
    hsqc.setPar('1 NCOEF', str(TD//6))   

WDW = hsqc.getPar('1 WDW') 
hsqc.setPar('1 WDW', '0')

PHC0 = hsqc.getPar('1 PHC0')
hsqc.setPar('1 PHC0','0')

# apply the embedded LP with the command xtrfp1
hsqc.launch('xtrfp1')
sleep(0.1)

# reset the parameters that have been fixed for the embedded LP
hsqc.setPar('1 ME_mod', '0')
hsqc.setPar('1 WDW', WDW)
hsqc.setPar('1 PHC0', PHC0)

if args.xfshear:
    hsqc.setPar('2 PH_mod', PH_mod)
    hsqc.setPar('2 BC_mod', BC_mod)

# ascertain the number of rows predicted by the embedded LP
TDeff = int(hsqc.getPar('1s TDeff'))
npred = TDeff - TD

# read from 2rr, 2ir, 2ri, 2ii files as given by xtrfp1
data2rr = dta.readspect2d(name="2rr")
data2ri = dta.readspect2d(name="2ri")
data2ir = dta.readspect2d(name="2ir")
data2ii = dta.readspect2d(name="2ii")

# run the custom LP
data = utils.interleave([data2rr + 1j*data2ri, data2ir + 1j*data2ii])[:TD]
data_pred = np.empty((npred, data.shape[1]), dtype=data.dtype)

pb = utils.ProgressbarThread(title='Custom LP in progress', maximum=data.shape[1])
sleep(0.2)

for i in range(data.shape[1]):
    data_pred[::2,i] = recurrent_forecast(data[::2,i], npred//2, ncoef=NCOEF)[TD//2:]
    data_pred[1::2,i] = recurrent_forecast(data[1::2,i], npred//2, ncoef=NCOEF)[TD//2:]
    pb.update()

# replace the embedded LP with newly predicted data 
data2rr[TD//2:TD//2+npred//2] = data_pred[0::2].real
data2ir[TD//2:TD//2+npred//2] = data_pred[1::2].real
data2ri[TD//2:TD//2+npred//2] = data_pred[0::2].imag
data2ii[TD//2:TD//2+npred//2] = data_pred[1::2].imag

# write data to respective files
dta.writespect2d(data2rr, name="2rr")
sleep(0.1)
dta.writespect2d(data2ri, name="2ri")
sleep(0.1)
dta.writespect2d(data2ir, name="2ir")
sleep(0.1)
dta.writespect2d(data2ii, name="2ii")
sleep(0.1)

# refresh display
hsqc.launch('re '+ a.expno)
pb.close()
