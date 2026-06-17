"""
This script converts a continuous echo train into a single average echo and then follows
whole-echo processing steps.

Suitable for qcpmg type pulse programs generating continuous trains of zero-separated 
echo segments. Having at least one zero point between individual echoes is necessary for 
a succsessful segmentation. A pulse program op_qcpmg enclosed in the package will ensure 
the acquired signal have such zeroes, so consider using it just on that purpose. 

Running the command cpmg_fp on a CPMG data set will produce a continuous spectrum, as
opposed to a discrete "spikelet" spectrum resulting from Topspin's fp command. There
is an option to save the averaged echo signal without processing, under a new EXPNO.

Usage requires Python 3.8+ environment

 - from shell (terminal):     python3 <script-name>
 - from TopSpin command line: xpy3 <script-name> 

written by Oleg Petrov (oleg.petrov@matfyz.cuni.cz)
version of Jan 10, 2026 
 
"""
import brukerIO
import numpy as np
import sys
import tkinter as tk

from bruker.api.topspin import Topspin
from bruker.data.nmr import *
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from pathlib import Path
from pybaselines.classification import _find_peak_segments
from scipy.optimize import leastsq, minimize
from statistics import mode
from utils import NMRDataSetAttributes, fft


# The function called on changing the number of echoes for averaging
def update_nech(val):
    global ydata
    ydata = np.mean(y2[:int(val)], axis=0) 
    figure.axes[1].lines[0].set_ydata(ydata.real)
    figure.axes[1].lines[1].set_ydata(ydata.imag)        
    figure.axes[1].relim()
    figure.axes[1].autoscale_view(scalex=False)
    canvas.draw()     
    
def process(ydata):
    '''
    Whole-echo acquisition data processing routine.

    Firstly, swap half-spaces around the echo maximum moving one part at the start,
    and the other to the end of the data array. Next, zero fill the array at the
    center according to the parameter SI. Then, Fourier transform it (with FCOR=1).
    Finally, apply automatic phase correction by minimizing the difference between
    real and imaginary parts of the spectrum. 

    When processed correctly, the imaginary part should be close to zero (follows from
    the echo symmetry). Regardless of whether the automatic phasing works out, you can
    always phase the spectrum manually by means of Topspin - firstly setting PHC0 and
    PHC1 such as to bring the real part of the spectrum visible in Topspin to zero,
    then adding 90 degrees to PHC0 (e.g. with the command .ph90).
    
    '''      
    # swap half-spaces around maximum position
    max_pos_rng = np.arange((2*len(ydata))//5, (3*len(ydata))//5)
    max_pos = np.argmax(abs(ydata[max_pos_rng])) + max_pos_rng[0]
    ydata = np.roll(ydata, -max_pos)
    
    # zero-filling 
    si = int(proton.getPar('SI'))
    if si > len(ydata):
        ydata = np.insert(ydata, -max_pos, np.zeros(si - len(ydata)))
    
    # Fourier transform 
    yfft = fft(ydata[::-1], fcor=1)

    # auto-phasing 
    pivot = len(yfft) // 2
    xdata = np.arange(-pivot, -pivot + yfft.size) / yfft.size
    skip = max(1, len(yfft) // 1024)

    def fun(p, xdata, yfft):
        re = (yfft * np.exp(1j * (p[0] + (p[1] * xdata)))).real
        im = (yfft * np.exp(1j * (p[0] + (p[1] * xdata)))).imag
        return np.sqrt(np.mean((re - im)**2))

    res = minimize(fun, [0., 0.], args=(xdata[::skip], yfft[::skip]), method='powell')

    if np.sum(yfft.real) > 0:
        phc0 = res.x[0] - 45*np.pi/180
    else:
        phc0 = res.x[0] + 135*np.pi/180

    phc1 = res.x[1]
    yfft *= np.exp(1.j * (phc0 + (phc1 * xdata )))

    # assign phc0 and phc1 values to corresponding Topspin parameters
    proton.setPar('PHC0', f'{phc0*180/np.pi:0.3f}')
    proton.setPar('PHC1', f'{phc1*180/np.pi:0.3f}')
    proton.setPar('status PH_mod', 1)
    
    # write processed data to disk:
    dta.writespect1dri(yfft.real, yfft.imag)
    ts.getDisplay().show(proton, newWindow = False)  
    
    root.destroy()      
    
def saveas_dialog():
    top = tk.Toplevel(root)
    top.geometry("450x150")
    top.title('Store the echo average under a new EXPNO')
    top.resizable(0, 0)
        
    fields = tk.Frame(top, pady=2)
    buttons = tk.Frame(top)

    tk.Label(fields, text="NAME = ").grid(column=0, row=0, sticky='w', padx=5, pady=1)
    tk.Label(fields, text="EXPNO = ").grid(column=0, row=1, sticky='w', padx=5, pady=1)
    tk.Label(fields, text="PROCNO = ").grid(column=0, row=2, sticky='w', padx=5, pady=1)
    tk.Label(fields, text="DIR = ").grid(column=0, row=3, sticky='w', padx=5, pady=1)
   
    name = tk.StringVar(value=a.name)
    expno = tk.StringVar(value=str(a.get_max_expno() + 1))
    procno = tk.StringVar(value=a.procno)
    datadir = tk.StringVar(value=a.dir)  

    tk.Entry(fields, textvariable=name, state='disabled', width=40).grid(column=1, row=0, sticky='e', padx=5, pady=1)
    tk.Entry(fields, textvariable=expno, width=40).grid(column=1, row=1, sticky='e', padx=5, pady=1)
    tk.Entry(fields, textvariable=procno, state='disabled', width=40).grid(column=1, row=2, sticky='e', padx=5, pady=1)
    tk.Entry(fields, textvariable=datadir, state='disabled', width=40).grid(column=1, row=3, sticky='e', padx=5, pady=1)

    def saveas(ydata):
        proton.launch('wrpa '+ expno.get())
        proton.launch('re '+ expno.get())
    
        a = NMRDataSetAttributes(dp.getCurrentDataset())
        dta = brukerIO.dataset([a.name, a.expno, a.procno, a.dir])
    
        # replace the original echo train with the echo average 
        dta.writefidc(ydata)
    
        # update relevant parameters
#        proton.launch('1 TD ' + str(len(ydata) * 2))

        top.destroy()
        
    tk.Button(buttons, text="Cancel", command=top.destroy).pack(side='right', padx=5, pady=5)
    tk.Button(buttons, text="OK", command=lambda: saveas(ydata)).pack(side='right', pady=5)

    fields.pack(anchor='e') 
    buttons.pack(anchor='e')
        
    top.grab_set()
    top.wait_window() 
             
# create TopSpin interface object
ts = Topspin()
dp = ts.getDataProvider()

# get the dataset visible on the screen as a NMRDataSet object
proton = dp.getCurrentDataset()
if not proton or proton.getDimension() > 1: 
    ts.showError("Please open a 1D data set ")
    sys.exit(0)
      
# create brukerIO dataset object for I/O operations
a = NMRDataSetAttributes(proton)
dta = brukerIO.dataset([a.name, a.expno, a.procno, a.dir])

# read the echo train:  
y = dta.readfidc(rmGRPDLY=False, applyNC=False)
x = dta.getxtime()[::2]

# split the echo train into individual echoes
starts, ends = _find_peak_segments(y == 0)
period  = mode(ends - starts)

if len(starts) == 1:
    ts.showError("Cannot find zero-separated segments in the signal:\nMake sure program works on proper data set.")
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

# average over y2 and thus get a single whole-echo signal
ydata = np.mean(y2, axis=0)

# create matplotlib figure 
figure = Figure(figsize=(1.25*6.4, 2.2*4.8))
ax1 = figure.add_subplot(211)
ax2 = figure.add_subplot(212)
figure.subplots_adjust(left=0.1, bottom=0.05, right=0.95, 
                       top=0.95, wspace=0.4, hspace=0.17)
ax1.set_xlabel('s')
ax1.xaxis.set_label_coords(1.03, -0.027) 
ax2.set_xlabel('pts')
ax2.xaxis.set_label_coords(1.02, -0.027) 

sl = np.log10(ax1.get_ylim()[1]).__floor__()
ax1.ticklabel_format(axis='y', scilimits=(sl,sl))
ax2.ticklabel_format(axis='y', scilimits=(sl,sl))

# plot 
ax1.plot(x, y.real, lw=0.9, label='Re')  
ax1.plot(x, y.imag, lw=0.9, label='Im')
ax2.plot(ydata.real, label='Re') 
ax2.plot(ydata.imag, label='Im') 

# add a second x-axis for echo numbering 
ax3 = ax1.twiny()
ax3.set_xlim(ax1.get_xlim())

ax3.set_xlabel('echo num.')
ax3.xaxis.set_label_coords(1.0, 1.01) 

xtick_skip = len(x2) // 8
xtick_locations = np.array(np.mean(x2, axis=1))[::xtick_skip]

ax3.set_xticks(xtick_locations)
ax3.set_xticklabels(np.arange(len(xtick_locations))*xtick_skip)

ax2.grid(alpha = 0.25)
ax3.grid(alpha = 0.25) 

ax1.legend(frameon=False) 
ax2.legend(frameon=False, title='Echo average', loc='upper right')  

# raise the window, await user's commands
root = tk.Tk()
root.title(a.get_ts_title())

controls = tk.Frame(root)
nech = tk.IntVar(value=len(y2))
tk.Label(controls, text='# echoes').grid(row=0, column=0, pady=(20,20), padx=(10,5), sticky='e')
tk.Label(controls, textvariable=nech, width=5).grid(row=0, column=2, ipadx=1, sticky='w')
tk.Scale(controls, from_=1, to=len(y2), variable=nech, orient='h', length=472, showvalue=0, command=update_nech).grid(row=0, column=1, pady=5)
tk.Button(controls, text="Process", command=lambda: process(ydata)).grid(row=0, column=3, padx=(10,0), sticky='w')
tk.Button(controls, text='Save Raw',command=saveas_dialog).grid(row=0, column=4, padx=5, sticky='w')
                
canvas = FigureCanvasTkAgg(figure, root)
NavigationToolbar2Tk(canvas, root)
controls.pack(side='bottom', anchor='w')
canvas.get_tk_widget().pack(side='top', fill='both', expand=True) 

root.mainloop()
