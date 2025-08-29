import h5py as h5
import numpy as np
import matplotlib
#matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.animation as animation
from mpl_toolkits.axes_grid1 import make_axes_locatable
import os, sys, time

#########################################################################################
# load arguments
infilename = sys.argv[1]
#outfilename = sys.argv[2]

f = h5.File(infilename, 'r')


#########################################################################################
def make_plot(data):
    fig = plt.figure(figsize=(6,6), dpi=125)
    ax = fig.add_subplot(111)

    #ax.clear()

    #data = history[10000:,1] # histogram the values only (first is always 0, so skip)
    #data = data[(data < 400000) & (data > 100)]
    
    dpc = 0.1
    cutoff = 90
    #print(np.arange(dpc,100+dpc,dpc))
    #print( np.concatenate( (np.arange(1,cutoff+1,1), np.arange(cutoff+1,100+dpc,dpc)) ) )
    
    bins = np.logspace(np.log10(100), np.log10(max(data)), 100)
    #bins = np.percentile(data, np.arange(dpc,100,dpc))
    #percentiles = np.arange(dpc,100,dpc)
    #percentiles = np.concatenate( (np.arange(0,cutoff,1), np.arange(cutoff+1,100,dpc)) )
    #bins = np.percentile(data, percentiles)
    #print(percentiles)

    counts, bins, _ = ax.hist(data, bins=bins, histtype='step', density=False)
    ax.clear()
    
    #print(counts*(sum(counts) * np.diff(bins)))
    
    # Calculate bin centers
    bin_centers = (bins[:-1] + bins[1:]) / 2

    # Calculate uncertainties (square root of counts)
    uncertainties = np.sqrt(counts)/(sum(counts) * np.diff(bins))
    
    counts, bins, _ = ax.hist(data, bins=bins, histtype='step', density=True)

    # Plot error bars
    #ax.errorbar(bin_centers, counts, yerr=uncertainties, fmt='none', ecolor='red', capsize=3)
    
    ax.set_xscale('log')
    ax.set_yscale('log')
    
    ax.plot(bins, 0.5/bins**1.4)

    ax.plot(bins, 7.5/bins**1.6)

    #ax.set_xlim(left=100)
    ax.set_xlabel(r'$x$', fontsize=24)
    ax.set_ylabel(r'$y$', fontsize=24)
    ax.tick_params(axis='x', labelsize=20)
    ax.tick_params(axis='y', labelsize=20)
        
    #plt.title(f'$t = {i}$')
    plt.show()
        
    return



#########################################################################################
def main():
   
    #for iKey, run_key in enumerate(f['Events'].keys()):
    #    print('Plot run', iKey+1, 'of', len(f['Events'].keys()))
    #    history = np.array(f['Events'][run_key]['activity_at_stasis_history'])[10000:,1]
    #    #print('history.shape =', history.shape)
    #    
    #    #print('Make plot')
    #    make_plot( history )
    
    history = np.concatenate(\
                [ np.array(f['Events'][run_key]['activity_at_stasis_history'])[10000:,1] \
                  for run_key in f['Events'].keys() ] )
    
    make_plot( history )
    

    print('Finished everything.')

    return 0

  
#########################################################################################
if __name__== "__main__":
    main()


